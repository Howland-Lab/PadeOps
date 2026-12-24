module dynamicTurbineMod
    use kind_parameters, only : rkind, clen
    use constants, only : zero, one, two, pi
    use exits, only : GracefulExit, message
    use mpi
!    use incompressibleGrid, only: igrid  ! for now, try to do this without the igrid object
    use actuatorDisk_filteredMod, only : actuatorDisk_filtered
    
    implicit none
    private
    public :: dynamicTurbine
    
    ! default module variables
    integer :: iounit

    type :: dynamicTurbine
        ! Additional degrees of freedom for turbine
        ! Modifies the forcing function by rebuilding the kernel and adjusting turbine velocity ud
        ! KSH 04/20/2024
        
        real(rkind) :: xloc, yloc, zloc  ! unperturbed turbine coordinates
        real(rkind) :: delx = zero, dely = zero, delz = zero  ! turbine position perturbation
        real(rkind) :: ut, vt, wt  ! turbine velocity direction components
        real(rkind) :: yaw, tilt, roll = zero  ! turbine angles 
        real(rkind) :: time  ! simulation time, non-dimensional
        real(rkind) :: surge_freq, surge_amplitude, pitch_amplitude
        real(rkind) :: phase_turbine = zero
        real(rkind) :: static_tilt ! mean tilt value -> tilt can vary sinusoidally around
        real(rkind) :: cT ! CT or CT'

        ! methods to implement motion: 
        logical :: use_dynamic_turbine
        logical:: use_simple_periodic, use_motion_timeseries
        logical :: use_cT_timeseries
        logical :: verbose

        ! Time series storage
        integer :: n_motion_timeseries = 0
        integer :: n_cT_timeseries = 0
        real(rkind), allocatable :: ts_motion_time(:), ts_surge(:), ts_pitch(:), ts_uturb(:)
        real(rkind), allocatable :: ts_cT_time(:), ts_cT(:)
        integer :: ts_motion_index = 1  ! current index in motion time series
        integer :: ts_cT_index = 1  ! current index in cT time series
        character(len=clen) :: motion_timeseries_file, cT_timeseries_file

        logical :: do_redraw = .false.  ! redraw turbine this timestep? 
        
        type(actuatorDisk_filtered), pointer :: turbine  ! TODO: make a generic basicTurbine class
        
    contains
        procedure :: init
        procedure :: destroy
        procedure :: time_advance 
        procedure :: sinusoid_motion_update
        procedure :: timeseries_motion_update
        procedure :: timeseries_cT_update
        procedure :: read_timeseries_motion
        procedure :: read_timeseries_cT
        procedure :: restore_restart_state
        
    end type

contains

subroutine init(this, turbine)
    class(dynamicTurbine), intent(inout)   :: this
    class(actuatorDisk_filtered), intent(in), target :: turbine  ! TODO make generic turbine
    
    logical :: use_dynamic_turbine = .true.
    logical :: use_simple_periodic = .true., use_motion_timeseries = .false.
    logical :: use_cT_timeseries = .false.
    logical :: verbose = .false.
    character(len=clen) :: fname, motion_timeseries_file, cT_timeseries_file
    real(rkind) :: surge_freq = zero, surge_amplitude = zero, pitch_amplitude = zero

    ! read namelist
    namelist /DYNAMICTURBINE/ use_simple_periodic, use_motion_timeseries, motion_timeseries_file, &
                              use_cT_timeseries, cT_timeseries_file, &
                              surge_freq, surge_amplitude, pitch_amplitude, &
                              verbose

    ioUnit = 55
    call turbine%get_fname(fname)  ! get inputfile name from turbine
    open(unit=ioUnit, file=trim(fname), form='FORMATTED', action="read")
    read(unit=ioUnit, NML=DYNAMICTURBINE)
    close(ioUnit)

    this%turbine => turbine
    this%verbose = verbose  ! add additional print statements
    this%time = zero  ! TODO - may need to pass a non-zero start-time in 
    call this%turbine%get_pos(this%xloc, this%yloc, this%zloc)
    call this%turbine%get_angle(this%yaw, this%tilt)  ! stored in DEGREES
    this%static_tilt = this%tilt

    ! save namelist variables
    this%use_dynamic_turbine = use_dynamic_turbine
    this%use_simple_periodic = use_simple_periodic  ! simple periodic motion given by sinusoid_motion_update
    this%use_motion_timeseries = use_motion_timeseries ! motion defined by time-series
    this%motion_timeseries_file = motion_timeseries_file ! time-series read in if use_motion_timeseries is true
    this%use_cT_timeseries = use_cT_timeseries  ! true if using a timeseries for CT / CT'
    this%cT_timeseries_file = cT_timeseries_file ! time-series read in if use_cT_timeseries is true
    this%surge_freq = surge_freq            ! surge frequency, non-dimensionalized
    this%surge_amplitude = surge_amplitude  ! surge amplitude =  u_d,max/U
    this%pitch_amplitude = pitch_amplitude  ! pitch amplitude, in degrees

    ! Validate flags
    if (this%use_simple_periodic .and. this%use_motion_timeseries) then
        call gracefulExit("Cannot specify both use_simple_periodic and use_motion_timeseries", 424)
    endif

    ! Read time series if specified
    if (this%use_motion_timeseries) then
        call this%read_timeseries_motion()
    endif

    if (this%use_cT_timeseries) then
        call this%read_timeseries_cT()
    endif
    ! set initial cT value (constant if use_cT_timeseries is false)
    this%cT = this%turbine%get_cT()

    call message(1, 'Initialized dynamicTurbine module')

end subroutine

subroutine destroy(this)
    class(dynamicTurbine), intent(inout) :: this
    if (allocated(this%ts_motion_time))  deallocate(this%ts_motion_time)
    if (allocated(this%ts_surge)) deallocate(this%ts_surge)
    if (allocated(this%ts_pitch)) deallocate(this%ts_pitch)
    if (allocated(this%ts_uturb))  deallocate(this%ts_uturb)
    if (allocated(this%ts_cT_time))   deallocate(this%ts_cT_time)
    if (allocated(this%ts_cT))   deallocate(this%ts_cT)
end subroutine

! do time advancement step - consider passing time instead of dt into this function !
subroutine time_advance(this, dt)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind), intent(in) :: dt
    real(rkind) :: tmp

    ! STEP 1: Update time
    this%time = this%time + dt

    ! STEP 2: first, update the position & velocity of the turbine (if not needed, skip time_advance)
    if (this%use_simple_periodic) then
        call this%sinusoid_motion_update(dt)
    else if (this%use_motion_timeseries) then
        call this%timeseries_motion_update()
    else
        call gracefulExit("Unknown or missing time advance type in DYNAMICTURBINE module", 423)
    endif

    if (this%use_cT_timeseries) call this%timeseries_cT_update()
    
    ! STEP 3: redraw the turbine forcing kernel
    if (this%do_redraw) then
        call this%turbine%set_pos(this%xloc + this%delx, this%yloc + this%dely, this%zloc + this%delz)
        call this%turbine%set_angle(this%yaw, this%tilt)

        ! now, redraw the turbine forcing kernel
        call this%turbine%redraw()

        ! and set do_redraw to false for the start of the next timestep
        this%do_redraw = .false.
    endif

    ! STEP 4: update turbine velocity and CT
    call this%turbine%set_ut(this%ut, this%vt, this%wt)
    call this%turbine%set_cT(this%cT)

    if (this%verbose) then
        tmp = this%turbine%get_udisk()
        call message(0, 'dynamicTurbine: time_advance called at t', this%time)
        call message(1, 'dynamicTurbine: position delta x', this%delx)
        call message(1, 'dynamicTurbine: velocity uturb', this%ut)
        ! call message(1, 'dynamicTurbine: velocity udisk', tmp)  ! this lags one time step
        if (this%pitch_amplitude > zero) then
            call message(1, 'dynamicTurbine: turbine tilt (deg.)', this%tilt)
        endif
        if (this%use_simple_periodic) then
            call message(1, 'dynamicTurbine: normalized turbine phase', this%phase_turbine)
        endif
    endif

end subroutine

! most basic case: sinusoidal variation
subroutine sinusoid_motion_update(this, dt)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind), intent(in) :: dt
    real(rkind) :: omega, omega_t

    if (.not. (this%surge_freq == zero)) then
        ! update the turbine phase
        this%phase_turbine = this%phase_turbine + this%surge_freq * dt
        this%phase_turbine = modulo(this%phase_turbine, one)

        ! update omega values
        omega = two * pi * this%surge_freq
        omega_t = two * pi * this%phase_turbine

        ! sinusoid needs updating every timestep as long as f != 0, A != 0
        this%do_redraw = .true.

        ! update surge velocity and position
        this%ut = this%surge_amplitude * cos(omega_t)
        this%delx = this%surge_amplitude / omega * sin(omega_t)
        ! update the pitch (tilt) as well
        this%tilt = this%pitch_amplitude * sin(omega_t) + this%static_tilt
    endif

end subroutine

subroutine read_timeseries(file_name, nchan, t_out, y_out, n_out, ierr_code, label)
    character(len=*), intent(in) :: file_name
    integer, intent(in) :: nchan
    real(rkind), allocatable, intent(out) :: t_out(:)
    real(rkind), allocatable, intent(out) :: y_out(:,:)   ! (n_out, nchan)
    integer, intent(out) :: n_out
    integer, intent(in) :: ierr_code
    character(len=*), intent(in) :: label

    integer :: unit_ts, ios, n, j
    real(rkind), allocatable :: row(:)

    unit_ts = 56
    n = 0
    allocate(row(nchan+1))  ! time + channels

    open(unit=unit_ts, file=trim(file_name), form='FORMATTED', action='read', iostat=ios)
    if (ios /= 0) call gracefulExit("Failed to open "//trim(label)//": "//trim(file_name), ierr_code)

    ! pass 1: count rows
    do
        read(unit_ts, *, iostat=ios) row
        if (ios /= 0) exit
        n = n + 1
    end do

    if (n < 2) call gracefulExit(trim(label)//" needs at least 2 rows", ierr_code+1)

    n_out = n
    allocate(t_out(n_out), y_out(n_out, nchan))

    ! pass 2: read values
    rewind(unit_ts)
    do n = 1, n_out
        read(unit_ts, *, iostat=ios) row
        if (ios /= 0) call gracefulExit("Error reading "//trim(label), ierr_code+2)
        t_out(n) = row(1)
        do j = 1, nchan
            y_out(n,j) = row(j+1)
        end do
    end do
    close(unit_ts)

    ! monotone time check
    do n = 2, n_out
        if (t_out(n) <= t_out(n-1)) then
            call gracefulExit(trim(label)//" time must be strictly increasing", ierr_code+3)
        end if
    end do

    deallocate(row)
end subroutine

subroutine read_timeseries_motion(this)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind), allocatable :: y(:,:)

    call read_timeseries(this%motion_timeseries_file, 3, &
                                 this%ts_motion_time, y, this%n_motion_timeseries, 425, "motion_timeseries_file")

    allocate(this%ts_surge(this%n_motion_timeseries), this%ts_pitch(this%n_motion_timeseries), this%ts_uturb(this%n_motion_timeseries))
    this%ts_surge = y(:,1)
    this%ts_pitch = y(:,2)
    this%ts_uturb = y(:,3)
    deallocate(y)

    this%ts_motion_index = 1
    if (this%verbose) call message(1, 'Done reading motion timeseries!')
end subroutine

subroutine read_timeseries_ct(this)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind), allocatable :: y(:,:)

    call read_timeseries(this%cT_timeseries_file, 1, &
                                 this%ts_cT_time, y, this%n_cT_timeseries, 525, "cT_timeseries_file")

    allocate(this%ts_cT(this%n_cT_timeseries))
    this%ts_cT = y(:,1)
    deallocate(y)

    this%ts_ct_index = 1
    if (this%verbose) call message(1, 'Done reading cT timeseries!')
end subroutine

subroutine timeseries_update(t, tarr, varr, n, idx, val)
    real(rkind), intent(in) :: t
    real(rkind), intent(in) :: tarr(:), varr(:)
    integer, intent(in) :: n
    integer, intent(inout) :: idx
    real(rkind), intent(out) :: val

    integer :: i
    real(rkind) :: t0, t1, a
    real(rkind), parameter :: eps = 1.0e-12_rkind

    ! time less than that in timeseries
    if (t <= tarr(1)) then
        idx = 1
        val = varr(1)
        return
    ! time greater than that in timeseries
    else if (t >= tarr(n)) then
        idx = n - 1
        val = varr(n)
        return
    end if
    ! determine time series index
    do while (idx < n-1)
        if (t <= tarr(idx+1)) exit
        idx = idx + 1
    enddo

    i = idx
    t0 = tarr(i)
    t1 = tarr(i+1)
    ! time exact in time series
    if (abs(t - t1) <= eps .and. i < n-1) then
        idx = i + 1
        val = varr(idx)
    else ! linear interp to time in time series
        a = (t - t0) / (t1 - t0)
        val = varr(i) + a * (varr(i+1) - varr(i))
    end if
end subroutine

subroutine timeseries_motion_update(this)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind) :: pitch_rel

    call timeseries_update(this%time, this%ts_motion_time, this%ts_surge, &
                          this%n_motion_timeseries, this%ts_motion_index, this%delx)

    call timeseries_update(this%time, this%ts_motion_time, this%ts_pitch, &
                          this%n_motion_timeseries, this%ts_motion_index, pitch_rel)

    call timeseries_update(this%time, this%ts_motion_time, this%ts_uturb, &
                          this%n_motion_timeseries, this%ts_motion_index, this%ut)

    this%tilt = pitch_rel + this%static_tilt
    this%do_redraw = .true.
end subroutine

subroutine timeseries_cT_update(this)
    class(dynamicTurbine), intent(inout) :: this

    call timeseries_update(this%time, this%ts_cT_time, this%ts_cT, &
                          this%n_cT_timeseries, this%ts_ct_index, this%cT)
end subroutine

subroutine restore_restart_state(this, restart_time, restart_phase)
    class(dynamicTurbine), intent(inout) :: this
    real(rkind), intent(in) :: restart_time
    real(rkind), intent(in) :: restart_phase

    ! Restore turbine's internal time
    this%time = restart_time

    ! Restore turbine motion state
    if (this%use_simple_periodic) then

        this%phase_turbine = modulo(restart_phase, one)

        if (this%surge_freq /= zero) then
            ! Reconstruct without advancing phase
            call this%sinusoid_motion_update(zero)
        else
            this%ut = zero
            this%delx = zero
            this%tilt = this%static_tilt
            this%do_redraw = .true.
        endif

    else if (this%use_motion_timeseries) then

        ! Reconstruct motion at restored time
        this%ts_motion_index = 1
        call this%timeseries_motion_update()

    else
        call gracefulExit("Unknown or missing motion type during turbine restart", 430)
    endif

    ! Restore thrust coefficient
    if (this%use_cT_timeseries) then
        this%ts_ct_index = 1
        call this%timeseries_cT_update()
    endif

    ! Redraw forcing kernel at restored position
    call this%turbine%set_pos( &
        this%xloc + this%delx, &
        this%yloc + this%dely, &
        this%zloc + this%delz)

    call this%turbine%set_angle(this%yaw, this%tilt)
    call this%turbine%redraw()

    this%do_redraw = .false.

    ! Restore turbine velocity and CT
    call this%turbine%set_ut(this%ut, this%vt, this%wt)
    call this%turbine%set_cT(this%cT)

    ! Temporary restart diagnostics
    call message(0, "Restored turbine time:", this%time)
    call message(0, "Restored turbine phase:", this%phase_turbine)
    call message(0, "Restored turbine displacement:", this%delx)
    call message(0, "Restored turbine velocity:", this%ut)
    call message(0, "Restored turbine tilt:", this%tilt)

end subroutine restore_restart_state

end module
