module budgets_phase_avg_mod
    ! general imports used within function
    use kind_parameters, only: rkind, clen
    use decomp_2d
    use incompressibleGrid, only: igrid  
    use exits, only: message, GracefulExit
    ! import time-average type to act as parent to phase-average type
    use budgets_time_avg_mod

    implicit none 
    private
    public :: budgets_phase_avg

    ! create phase-average type as child to time-average type
    type, extends(budgets_time_avg) :: budgets_phase_avg
        private
        ! phase fields needed for phase-averaged budgets
        ! note that this CANNOT be read in via a namelist -> use budget_multi_phase_avg!
        real(rkind) :: phase
        real(rkind) :: tol
    contains
        procedure :: phase_init
        procedure :: phase_doBudgets
    
    end type budgets_phase_avg

contains

    subroutine phase_init(this, inputfile, igrid_sim, phase, tol, cfg)
        class(budgets_phase_avg), intent(inout), target :: this
        character(len=*), intent(in) :: inputfile
        type(igrid), intent(inout), target :: igrid_sim

        real(rkind), intent(in) :: phase, tol
        type(time_budget_config), intent(in), optional :: cfg

        integer :: iphase
        integer :: phase_restart_counter
        character(len=clen) :: phase_str

        ! Ensure phase is in correct range
        if ((phase < 0.0_rkind) .or. (phase > 1.0_rkind)) then
            call GracefulExit("Phase must be between 0-1.", 100)
        endif

        this%phase = phase
        this%tol = tol

        ! Construct phase-specific filename suffix
        iphase = nint(this%phase * 100.0_rkind)
        write(phase_str, "(A6,I3.3)") "_phase", iphase

        ! Initialize parent budget
        if (present(cfg)) then
            if (cfg%restart_budgets) then
                ! Read this phase's individual restart counter
                call read_phase_restart_counter( &
                    cfg%restart_dir, &
                    cfg%restart_rid, &
                    cfg%restart_tid, &
                    trim(phase_str), &
                    phase_restart_counter)

                call message(0, "Restarting phase budget", phase)
                call message(0, "Phase restart counter", &
                            real(phase_restart_counter,rkind))

                ! Initialize parent using phase-specific suffix and counter
                call this%init(inputfile, igrid_sim, cfg, &
                    phase_mode=.true., &
                    file_suffix=trim(phase_str), &
                    restart_counter_override=phase_restart_counter)
            else
                call this%init(inputfile, igrid_sim, cfg, &
                    phase_mode=.true., &
                    file_suffix=trim(phase_str))
            endif
        else
            call this%init(inputfile, igrid_sim, &
                phase_mode=.true., &
                file_suffix=trim(phase_str))
        endif

        call message(0, "Phase budget initialized: file_suffix = "//trim(this%file_suffix))
    end subroutine phase_init

    subroutine phase_doBudgets(this, sim_curr_phase, forceDump)
        class(budgets_phase_avg), intent(inout), target :: this
        real(rkind), intent(in) :: sim_curr_phase
        logical, intent(in), optional :: forceDump
        ! check if we need to calculate budget
        logical :: runBudget
        runBudget = check_runBudget(sim_curr_phase, this%phase, this%tol)

        write(*,*) "PHASE DEBUG: ", &
            this%phase, &
            sim_curr_phase, &
            runBudget, &
            this%forceDump, &
            this%get_counter()
                
        call this%AssembleStorage()
        ! update force dump
        call this%updateForceDump(forceDump)
        ! if current phase, then call time-average doBudgets on current budget
        if (runBudget) then
            call message(0, "Updating phase budget for phase", this%phase)
            call this%doBudgets(forceDump) ! calls time average doBudgets
        else if (this%forceDump) then
            call this%dumpBudget()
            call message(0,"Dumped a phase budget .stt file")
            this%forceDump = .FALSE.
        end if

        write(*,*) "PHASE COUNTER AFTER UPDATE: ", &
            this%phase, this%get_counter()
    end subroutine phase_doBudgets

    pure function check_runBudget(sim_curr_phase, budget_phase, tol) result(runBudget)
        real(rkind), intent(in) :: sim_curr_phase, budget_phase, tol
        logical :: runBudget
        real(rkind) :: wrapped_tol

        runBudget = .FALSE.
        ! if sim_curr_phase isn't within tol of 0 or 1, simple check
        if (abs(sim_curr_phase - budget_phase) < tol) then
            runBudget = .TRUE.
        end if
        ! if sim_curr_phase is within tol of 1
        if (budget_phase + tol > 1.0_rkind) then
            wrapped_tol = budget_phase + tol - 1.0_rkind
            if (sim_curr_phase < wrapped_tol) then
                runBudget = .TRUE.
            end if
        end if
        ! if sim_curr_phase is within tol of 0
        if (budget_phase - tol < 0.0_rkind) then
            wrapped_tol = 1.0_rkind + (budget_phase - tol)
            if (sim_curr_phase > wrapped_tol) then
                runBudget = .TRUE.
            end if
        end if
    end function check_runBudget

    subroutine read_phase_restart_counter(dir, runID, timeID, file_suffix, counter)
        character(len=*), intent(in) :: dir, file_suffix
        integer, intent(in) :: runID, timeID
        integer, intent(out) :: counter

        character(len=2) :: run_str
        character(len=6) :: time_str
        character(len=clen) :: fname

        integer :: unit, ios

        write(run_str, "(I2.2)") runID
        write(time_str, "(I6.6)") timeID

        fname = trim(dir)//"/Run"//trim(run_str)// &
                "_budget_counter_t"//trim(time_str)// &
                trim(file_suffix)//".dat"

        open(newunit=unit, file=trim(fname), status="old", &
            action="read", iostat=ios)

        if (ios /= 0) then
            call GracefulExit("Missing phase restart counter: "//trim(fname), 611)
        endif

        read(unit, *, iostat=ios) counter
        close(unit)

        if (ios /= 0) then
            call GracefulExit("Failed to read phase restart counter: "//trim(fname), 612)
        endif

        if (counter < 1) then
            call GracefulExit("Invalid phase restart counter: "//trim(fname), 613)
        endif

    end subroutine read_phase_restart_counter

    ! subroutine phase_dump_budget_field(this, field, fieldID, BudgetID)
    !     use decomp_2d_io
    !     class(budgets_phase_avg), intent(inout) :: this
    !     real(rkind), dimension(this%igrid_sim%gpC%xsz(1),this%igrid_sim%gpC%xsz(2),this%igrid_sim%gpC%xsz(3)), intent(in) :: field
    !     integer, intent(in) :: fieldID, BudgetID
    !     character(len=clen) :: fname, tempname 
    !     character(len=clen) :: budgets_dir
    !     ! write budget to file that includes the phase
    !     budgets_dir = this%get_budgets_dir()
    !     write(tempname,"(A3,I2.2,A7,I1.1,A5,I2.2,A2,I6.6,A2,I6.6,A6,I3.3,A4)") "Run", this%get_run_id(), "_budget", BudgetID, &
    !         "_term", fieldID, "_t", this%igrid_sim%step,"_n", this%get_counter(),"_phase", this%iphase,".s3D"
    !     fname = budgets_dir(:len_trim(budgets_dir))//"/"//trim(tempname)
    !     call decomp_2d_write_one(1,field,fname, this%igrid_sim%gpC)
    !     call message(0,"Dumped a phase budget file")
    ! end subroutine phase_dump_budget_field

end module budgets_phase_avg_mod