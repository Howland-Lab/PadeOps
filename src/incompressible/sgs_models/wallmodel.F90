subroutine destroyWallModel(this)
   class(sgs_igrid), intent(inout) :: this
   deallocate(this%tauijWM, this%tauijWMhat_inZ, this%tauijWMhat_inY)
   if (allocated(this%filteredSpeedSq)) deallocate(this%filteredSpeedSq)

   ! WXL 01202026
   if (allocated(this%z0_xy_C)) deallocate(this%z0_xy_C)
   !if (allocated(this%z0_xy_Z)) deallocate(this%z0_xy_Z)
   
end subroutine

subroutine initWallModel(this, SurfaceFilterFact)
   class(sgs_igrid), intent(inout) :: this
   real(rkind), intent(in) :: SurfaceFilterFact

   this%useWallModel = .true.
   allocate(this%tauijWM(this%gpE%xsz(1),this%gpE%xsz(2),this%gpE%xsz(3),2))
   allocate(this%tauijWMhat_inZ(this%sp_gpE%zsz(1),this%sp_gpE%zsz(2),this%sp_gpE%zsz(3),2))
   allocate(this%tauijWMhat_inY(this%sp_gpE%ysz(1),this%sp_gpE%ysz(2),this%sp_gpE%ysz(3),2))
   this%tauijWM = 0.d0
   this%tauijWMhat_inZ = dcmplx(0.d0, 0.d0)
   this%tauijWMhat_inY = dcmplx(0.d0, 0.d0)
   select case(this%WallModel)
   case (1) ! Standard Moeng Wall model

   case (2) ! Bou-Zeid Wall model
      allocate(this%filteredSpeedSq(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)))

      ! (EYS 07142024) START: To allocate resources for temporal filtering
      allocate(this%WallMFactors(this%gpC%xsz(1),this%gpC%xsz(2)))    
      allocate(this%WallMEpsilon(this%gpC%xsz(1),this%gpC%xsz(2)))     
      allocate(this%WallMUmatching(this%gpC%xsz(1),this%gpC%xsz(2)))    
      allocate(this%WallMVmatching(this%gpC%xsz(1),this%gpC%xsz(2)))    
      this%WallMUmatching = 0.1d0    
      this%WallMVmatching = 0.1d0  

      call this%spectC%ResetSurfaceFilter(SurfaceFilterFact)  
      call message(2,"Bou-Zeid wall model set up with a filter factor:", SurfaceFilterFact)  
      ! (EYS 07142024) END
   case default
      call gracefulExit("Invalid choice of Wallmodel.",324)
   end select

   if (this%useFullyLocalWM) then
      allocate(this%usurf_filt(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%vsurf_filt(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%Tmatch_filt(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%ustar_surf(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%wTheta_surf(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%PsiM_surf(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%Linv_surf(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%T_surf(this%gpC%zsz(1),this%gpC%zsz(2)))
      allocate(this%filteredSpeedSq(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)))
      
! Howland: Added 1/25/21
      call this%spectC%ResetSurfaceFilter(SurfaceFilterFact)
      call message(2,"Fully local wall model set up with a filter factor:", SurfaceFilterFact)
   end if 

   if (this%isStratified .or. this%initspinup) then
      allocate(this%q3HAT_AtWall(this%sp_gpE%zsz(1),this%sp_gpE%zsz(2)))
      this%q3HAT_AtWall = dcmplx(0.d0, 0.d0)
   end if 
   
   this%T_surf_mean=0.d0
   
end subroutine


! (WXL 08132026) START: restart support for the temporally filtered matching
! velocities used by the Bou-Zeid wall model (TemporalFilter = .TRUE.).
! Without this, WallMUmatching/WallMVmatching are reset to 0.1 at every restart
! and the exponential filter needs O(dz/(2*kappa*WMEpsilonFact)) of simulation
! time to recover, so the wall stress is far too small right after each restart.
!
! The two fields live on the x-pencil (x,y) footprint of gpC and are only
! meaningful on the ranks that own the first z-slab (the ranks that supply the
! matching level to computeWallStress), so they are stored as a single global
! (nx,ny) plane, written from global z-level 1 and read back by every rank
! according to its own (x,y) footprint.
subroutine dumpWallModelRestart(this, outputdir, runID, tid)
   use decomp_2d_io, only: decomp_2d_write_plane
   class(sgs_igrid), intent(in) :: this
   character(len=*), intent(in) :: outputdir
   integer, intent(in) :: runID, tid
   real(rkind), dimension(:,:,:), allocatable :: buff
   character(len=clen) :: tempname, fname
   integer :: k

   if (.not. this%TemporalFilter) return
   if (.not. allocated(this%WallMUmatching)) return

   allocate(buff(this%gpC%xsz(1), this%gpC%xsz(2), this%gpC%xsz(3)))

   do k = 1, this%gpC%xsz(3)
      buff(:,:,k) = this%WallMUmatching
   end do
   write(tempname,"(A7,A4,I2.2,A5,I0.6)") "RESTART", "_Run", runID, "_wmu.", tid
   fname = outputdir(:len_trim(outputdir))//"/"//trim(tempname)
   call decomp_2d_write_plane(1, buff, 3, 1, fname, this%gpC)

   do k = 1, this%gpC%xsz(3)
      buff(:,:,k) = this%WallMVmatching
   end do
   write(tempname,"(A7,A4,I2.2,A5,I0.6)") "RESTART", "_Run", runID, "_wmv.", tid
   fname = outputdir(:len_trim(outputdir))//"/"//trim(tempname)
   call decomp_2d_write_plane(1, buff, 3, 1, fname, this%gpC)

   deallocate(buff)

   call message(1, "Just dumped the wall model matching velocities (RESTART_*_wmu/wmv)")
end subroutine

subroutine readWallModelRestart(this, inputdir, runID, tid, u, v)
   class(sgs_igrid), intent(inout) :: this
   character(len=*), intent(in) :: inputdir
   integer, intent(in) :: runID, tid
   real(rkind), dimension(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)), intent(in) :: u, v
   character(len=clen) :: tempname, fnameU, fnameV
   logical :: haveU, haveV, okU, okV
   integer :: kmatch

   if (.not. this%TemporalFilter) return
   if (.not. allocated(this%WallMUmatching)) return

   write(tempname,"(A7,A4,I2.2,A5,I0.6)") "RESTART", "_Run", runID, "_wmu.", tid
   fnameU = inputdir(:len_trim(inputdir))//"/"//trim(tempname)
   write(tempname,"(A7,A4,I2.2,A5,I0.6)") "RESTART", "_Run", runID, "_wmv.", tid
   fnameV = inputdir(:len_trim(inputdir))//"/"//trim(tempname)

   inquire(file=trim(fnameU), exist=haveU)
   inquire(file=trim(fnameV), exist=haveV)

   okU = .false.; okV = .false.
   if (haveU .and. haveV) then
      call this%readWallModelPlane(this%WallMUmatching, fnameU, okU)
      call this%readWallModelPlane(this%WallMVmatching, fnameV, okV)
   end if

   if (okU .and. okV) then
      call message(1, "Wall model matching velocities restored from the RESTART files")
   else
      ! Older restart files do not carry the filter state (and a file written on
      ! a different grid is unusable). Seeding the filter with the instantaneous
      ! matching-plane velocity is a much better guess than the 0.1
      ! initialization, but it is not the filtered state.
      kmatch = min(this%WM_matchingIndex, this%gpC%xsz(3))
      this%WallMUmatching = u(:,:,kmatch)
      this%WallMVmatching = v(:,:,kmatch)
      call message(0, "WARNING: could not read RESTART_*_wmu/wmv for the wall model temporal filter.")
      call message(1, "Seeding the filter with the instantaneous matching-plane velocity instead.")
   end if

end subroutine

subroutine readWallModelPlane(this, plane, fname, success)
   use kind_parameters, only: mpirkind
   class(sgs_igrid), intent(in) :: this
   real(rkind), dimension(this%gpC%xsz(1),this%gpC%xsz(2)), intent(inout) :: plane
   character(len=*), intent(in) :: fname
   logical, intent(out) :: success
   integer, dimension(2) :: sizes, subsizes, starts
   integer(kind=MPI_OFFSET_KIND) :: disp, filesize, expectedsize
   integer :: newtype, fh, ierr, readerr, nbytes
   integer :: myok, allok

   external :: MPI_FILE_OPEN, MPI_FILE_SET_VIEW, MPI_FILE_READ_ALL, MPI_FILE_CLOSE, MPI_FILE_GET_SIZE
   external :: MPI_ALLREDUCE

   success = .false.

   ! Global (nx,ny) plane, each rank picking up its own x-pencil footprint.
   ! Ranks that share an (x,y) footprint (different z-slabs) read the same data.
   sizes(1)    = this%gpC%xsz(1);    sizes(2)    = this%gpC%ysz(2)
   subsizes(1) = this%gpC%xsz(1);    subsizes(2) = this%gpC%xsz(2)
   starts(1)   = this%gpC%xst(1)-1;  starts(2)   = this%gpC%xst(2)-1

   call MPI_FILE_OPEN(mpi_comm_world, trim(fname), MPI_MODE_RDONLY, MPI_INFO_NULL, fh, ierr)
   if (ierr .ne. MPI_SUCCESS) return

   ! Guard against a restart file written on a different grid
   call MPI_TYPE_SIZE(mpirkind, nbytes, ierr)
   call MPI_FILE_GET_SIZE(fh, filesize, ierr)
   expectedsize = int(sizes(1),MPI_OFFSET_KIND)*int(sizes(2),MPI_OFFSET_KIND)*int(nbytes,MPI_OFFSET_KIND)
   if (filesize .ne. expectedsize) then
      call MPI_FILE_CLOSE(fh, ierr)
      call message(0, "WARNING: wall model RESTART plane has an unexpected size; ignoring it.")
      return
   end if

   call MPI_TYPE_CREATE_SUBARRAY(2, sizes, subsizes, starts, MPI_ORDER_FORTRAN, &
                                 mpirkind, newtype, ierr)
   call MPI_TYPE_COMMIT(newtype, ierr)
   disp = 0_MPI_OFFSET_KIND
   call MPI_FILE_SET_VIEW(fh, disp, mpirkind, newtype, 'native', MPI_INFO_NULL, ierr)
   call MPI_FILE_READ_ALL(fh, plane, subsizes(1)*subsizes(2), mpirkind, MPI_STATUS_IGNORE, readerr)
   call MPI_FILE_CLOSE(fh, ierr)
   call MPI_TYPE_FREE(newtype, ierr)

   ! A failed read leaves `plane` holding garbage, which would be far worse than
   ! the fallback seeding, so only claim success when the read actually worked.
   ! All ranks must agree, otherwise some would restore the filter state from
   ! the file while others silently fall back to a different seeding.
   myok = 0
   if (readerr .eq. MPI_SUCCESS) myok = 1
   call MPI_ALLREDUCE(myok, allok, 1, MPI_INTEGER, MPI_MIN, mpi_comm_world, ierr)
   success = (allok .eq. 1)
   if (.not. success) call message(0, "WARNING: failed to read the wall model RESTART plane.")

end subroutine
! (WXL 08132026) END

subroutine computeWallStress(this, u, v, T, uhat, vhat, That, xline, dt)
   class(sgs_igrid), intent(inout) :: this
   complex(rkind), dimension(this%sp_gpC%ysz(1),this%sp_gpC%ysz(2),this%sp_gpC%ysz(3)), intent(in) :: uhat, vhat, That
   real(rkind), dimension(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)), intent(in) :: u, v, T
   complex(rkind), dimension(:,:,:), pointer :: cbuffz, cbuffy
  
   ! (EYS 07032024) START: Added for for loop and nondimensional x values
   integer :: locator_min(1), locator_max(1), k, j  
   real(rkind), dimension(this%gpC%xsz(1)), intent(in) :: xline   
   real(rkind) :: matchingloc, dt  
   ! (EYS 07032024) END
    
   cbuffz => this%cbuffzC(:,:,:,1)
   cbuffy => this%cbuffyC(:,:,:,1)
   
   call this%compute_and_bcast_surface_Mn(u, v, uhat, vhat, That)

   if (this%useFullyLocalWM) then
        ! No temperature filter
        !call this%getfilteredMatchingVelocity(uhat, vhat, T)
        ! Filter temperature
        call this%getfilteredMatchingVelocity(uhat, vhat, That)
        call this%compute_surface_stress()
   else
        
        select case (this%WallModel)
        case (1) ! Standard Moeng Wall model
           this%WallMFactor = -this%ustar*this%ustar/(this%Uspmn + 1.D-13)

           ! Tau_13
           call transpose_y_to_z(uhat, cbuffz, this%sp_gpC)
           this%tauijWMhat_inZ(:,:,1,1) = this%WallMFactor*cbuffz(:,:,this%WM_matchingIndex) 
           call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,1), this%tauijWMhat_inY(:,:,:,1), this%sp_gpE)
           call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,1), this%tauijWM(:,:,:,1))

           ! Tau_23
           call transpose_y_to_z(vhat, cbuffz, this%sp_gpC)
           this%tauijWMhat_inZ(:,:,1,2) = this%WallMFactor*cbuffz(:,:,this%WM_matchingIndex) 
           call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,2), this%tauijWMhat_inY(:,:,:,2), this%sp_gpE)
           call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,2), this%tauijWM(:,:,:,2))

        case (2) ! Bou-zeid Wall model 
            this%WallMFactor = -(kappa/(log(this%dz/(two*this%z0)) - this%PsiM))**2 

            ! (EYS 07142024) START: To add temporal filtering of wall shear stress
            if (this%TemporalFilter) then
                this%WallMEpsilon = this%WMEpsilonFact * 2.0d0 * kappa * dt / this%dz
                ! this%WallMEpsilon = this%WMEpsilonFact     ! EYS 02192025: constant filter value
            else 
                this%WallMEpsilon = 1.0d0
            end if

            if (this%z0_field) then
                ! Assign 2d array of z0
                ! WRITE CODE HERE.
                if (this%use_z0_field) then

                     !call message(1, "use z0 field")
                     !call message(1, 'xsz1 = ', this%gpC%xsz(1))
                     !call message(1, 'xsz2 = ', this%gpC%xsz(2))
                     !do j = 1, this%gpC%xsz(1)
                     !    do k = 1, this%gpC%xsz(2) 
                     !        call message(2, 'z0_xy_C = ', this%z0_xy_C(j,k))
                     !    end do
                     !end do

                    matchingloc = real(this%WM_matchingIndex)-real(one)/real(two)
                    this%WallMFactors = -(kappa / (log((this%dz*matchingloc - this%zd) / this%z0_xy_C) - this%PsiM))**2
                    ! call message(1,'matchingloc = ', matchingloc)
                    ! call message(1,'zd = ', this%zd)

                    !call message(2, 'use z0_field')
                    !do j = 1, this%gpC%xsz(1)
                    !    do k = 1, this%gpC%xsz(2) 
                    !        call message(2, 'WallMFactors = ', this%WallMFactors(j,k))
                    !    end do
                    !end do
                    !call message(2, 'use z0_field')

                else
                    ! Set default to z0 
                    this%WallMFactors = -(kappa / (log(this%dz / (two * this%z0)) - this%PsiM))**2

                    ! Matching location for computing wall factor
                    locator_min = minloc(abs(xline - this%z02_startx))
                    locator_max = minloc(abs(xline - this%z02_endx))
                    matchingloc = real(this%WM_matchingIndex)-real(one)/real(two)

                    ! if (nrank == 0) then
                    !   open(unit=99, file='wm_debug.out', status='unknown', position='append')
                    !   write(*,*) 'locator_min = ', locator_min
                    !   write(*,*) 'locator_max = ', locator_max
                    !   close(99)
                    ! end if
                    ! call message(2, 'locator_min = ', locator_min(1))
                    ! call message(2, 'locator_max = ', locator_max(1))

                    ! EYS CTR implementation of roughness parameterization (used currently)
                    this%WallMFactors(locator_min(1):locator_max(1),:) = -(kappa / (log((this%dz*matchingloc - this%zd) / this%z02) - this%PsiM))**2
                     !call message(2, 'not use z0_field')
                     !do j = 1, this%gpC%xsz(1)
                     !    do k = 1, this%gpC%xsz(2) 
                     !        call message(2, 'WallMFactors = ', this%WallMFactors(j,k))
                     !    end do
                     !end do
                     !call message(2, 'not use z0_field')
                end if 

                call this%getfilteredSpeedSqAtWall(uhat, vhat)

                ! Calculates -ustar**2 
                do k = 1, this%gpC%xsz(3)
                    this%filteredSpeedSq(:,:,k) = this%WallMFactors(:,:) * this%filteredSpeedSq(:,:,k)
                end do                    

                call this%spectC%fft(this%filteredSpeedSq, cbuffy)
                call transpose_y_to_z(cbuffy, cbuffz, this%sp_gpC)
                
                ! tau_13
                this%tauijWMhat_inZ(:,:,1,1) = (this%umn/this%Uspmn) * cbuffz(:,:,this%WM_matchingIndex)
                !this%tauijWMhat_inZ(:,:,1,1) = this%tauijWMhat_inZ(:,:,1,1) * this%WallMFactors(:,:)
                 !do j = 1, this%sp_gpE%zsz(1)
                 !    do k = 1, this%sp_gpE%zsz(2) 
                 !        call message(2, 'tau13 = ', real(this%tauijWMhat_inZ(j,k,1,1),kind=8))
                 !    end do
                 !end do
                 !call message(2, "use_z0_field")
                ! call message(2, 'tau13 = ', real(this%tauijWMhat_inZ(5,5,1,1),kind=8))
                call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,1), this%tauijWMhat_inY(:,:,:,1), this%sp_gpE)
                call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,1), this%tauijWM(:,:,:,1))
                ! tau_23
                this%tauijWMhat_inZ(:,:,1,2) = (this%vmn/this%Uspmn) * cbuffz(:,:,this%WM_matchingIndex)
                !this%tauijWMhat_inZ(:,:,1,2) = this%tauijWMhat_inZ(:,:,1,2) * this%WallMFactors(:,:)
                 !do j = 1, this%sp_gpE%zsz(1)
                 !    do k = 1, this%sp_gpE%zsz(2) 
                 !        call message(2, 'tau23 = ', real(this%tauijWMhat_inZ(j,k,1,2),kind=8))
                 !    end do
                 !end do
                 !call message(2, "use_z0_field")
                call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,2), this%tauijWMhat_inY(:,:,:,2), this%sp_gpE)
                call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,2), this%tauijWM(:,:,:,2))
            
            else
                call this%getfilteredSpeedSqAtWall(uhat, vhat)
                do k = 1, this%gpC%xsz(3)
                    this%filteredSpeedSq(:,:,k) = this%WallMFactor * this%filteredSpeedSq(:,:,k)
                end do                    
                call this%spectC%fft(this%filteredSpeedSq, cbuffy)
                call transpose_y_to_z(cbuffy, cbuffz, this%sp_gpC)

                ! tau_13
                this%tauijWMhat_inZ(:,:,1,1) = (this%umn/this%Uspmn) * cbuffz(:,:,this%WM_matchingIndex)
                 !do j = 1, this%sp_gpE%zsz(1)
                 !    do k = 1, this%sp_gpE%zsz(2) 
                 !        call message(2, 'tau13 = ', real(this%tauijWMhat_inZ(j,k,1,1),kind=8))
                 !    end do
                 !end do
                 !call message(2, "not use_z0_field")
                call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,1), this%tauijWMhat_inY(:,:,:,1), this%sp_gpE)
                call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,1), this%tauijWM(:,:,:,1))

                ! tau_23
                this%tauijWMhat_inZ(:,:,1,2) = (this%vmn/this%Uspmn) * cbuffz(:,:,this%WM_matchingIndex)
                 !do j = 1, this%sp_gpE%zsz(1)
                 !    do k = 1, this%sp_gpE%zsz(2) 
                 !        call message(2, 'tau23 = ', real(this%tauijWMhat_inZ(j,k,1,2),kind=8))
                 !    end do
                 !end do
                 !call message(2, "not use_z0_field")
                call transpose_z_to_y(this%tauijWMhat_inZ(:,:,:,2), this%tauijWMhat_inY(:,:,:,2), this%sp_gpE)
                call this%spectE%ifft(this%tauijWMhat_inY(:,:,:,2), this%tauijWM(:,:,:,2))
            end if
            ! (EYS 07142024) END
        end select
   end if 
end subroutine

subroutine embed_WM_stress(this)
   class(sgs_igrid), intent(inout) :: this
   
   if(this%gpE%xst(3)==1) then
      this%tau_13(:,:,1) = this%tauijWM(:,:,1,1)
      this%tau_23(:,:,1) = this%tauijWM(:,:,1,2)
   endif
end subroutine 

subroutine embed_WM_PotTflux(this)
   class(sgs_igrid), intent(inout) :: this

   if(this%gpE%xst(3)==1) then
      this%q3E(:,:,1) = this%wTh_surf
   endif
end subroutine 


subroutine computeWall_PotTFlux(this)
   class(sgs_igrid), intent(inout) :: this
 
   if (nrank == 0) then
      this%q3HAT_AtWall(1,1) = cmplx(this%wTh_surf/this%MeanFact,zero,rkind)
   end if

end subroutine

subroutine compute_and_bcast_surface_Mn(this, u, v, uhat, vhat, That )
    use mpi
    !use constants, only: four
    use kind_parameters, only: mpirkind
    class(sgs_igrid), intent(inout), target :: this
    complex(rkind), dimension(this%sp_gpC%ysz(1),this%sp_gpC%ysz(2),this%sp_gpC%ysz(3)), intent(in) :: uhat, vhat, That
    real(rkind), dimension(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)), intent(in) :: u, v
    real(rkind), dimension(:,:,:), pointer :: rbuff
    complex(rkind), dimension(:,:,:), pointer :: cbuff
    integer :: ierr

    rbuff => this%rbuffxC(:,:,:,1)
    cbuff => this%cbuffyC(:,:,:,1)
    rbuff = sqrt(u*u + v*v)
    call this%spectC%fft(rbuff,cbuff)

    if (nrank == 0) then
        this%Umn = real(uhat(1,1,this%WM_matchingIndex),rkind)*this%meanFact
        this%Vmn = real(vhat(1,1,this%WM_matchingIndex),rkind)*this%meanFact
        this%Uspmn = real(cbuff(1,1,this%WM_matchingIndex),rkind)*this%meanFact
        if (this%isStratified .or. this%initSpinUp) this%Tmn = real(That(1,1,1),rkind)*this%meanFact
    end if
    call mpi_bcast(this%Umn,1,mpirkind,0,mpi_comm_world,ierr)
    call mpi_bcast(this%Vmn,1,mpirkind,0,mpi_comm_world,ierr)
    call mpi_bcast(this%Uspmn,1,mpirkind,0,mpi_comm_world,ierr)
    if (this%isStratified .or. this%initSpinup) call mpi_bcast(this%Tmn,1,mpirkind,0,mpi_comm_world,ierr)

    call this%getSurfaceQuantities() 
end subroutine

subroutine getfilteredSpeedSqAtWall(this, uhatC, vhatC)
    class(sgs_igrid), intent(inout), target :: this
    complex(rkind), dimension(this%sp_gpC%ysz(1),this%sp_gpC%ysz(2),this%sp_gpC%ysz(3)), intent(in) :: uhatC, vhatC

    real(rkind), dimension(:,:,:), pointer :: rbuffx1, rbuffx2
    complex(rkind), dimension(:,:,:), pointer :: cbuffy, tauWallH
    integer :: k   ! (EYS 07142025)

    cbuffy => this%cbuffyC(:,:,:,1); tauWallH => this%cbuffzC(:,:,:,1)     
    rbuffx1 => this%filteredSpeedSq; rbuffx2 => this%rbuffxC(:,:,:,1)

    call transpose_y_to_z(uhatC,tauWallH,this%sp_gpC)
    call this%spectC%SurfaceFilter_ip(tauWallH(:,:,this%WM_matchingindex)) 
    call transpose_z_to_y(tauWallH,cbuffy, this%sp_gpC)
    call this%spectC%ifft(cbuffy,rbuffx1)

    call transpose_y_to_z(vhatC,tauWallH,this%sp_gpC)
    call this%spectC%SurfaceFilter_ip(tauWallH(:,:,this%WM_matchingindex))
    call transpose_z_to_y(tauWallH,cbuffy, this%sp_gpC)
    call this%spectC%ifft(cbuffy,rbuffx2)

    ! (EYS 07142024) START: Temporal filter operation for matching velocity components
    if (this%TemporalFilter) then 
        this%WallMUmatching = (1.d0 - this%WallMEpsilon) * this%WallMUmatching + this%WallMEpsilon * rbuffx1(:,:,this%WM_matchingIndex)
        this%WallMVmatching = (1.d0 - this%WallMEpsilon) * this%WallMVmatching + this%WallMEpsilon * rbuffx2(:,:,this%WM_matchingIndex)
        
        do k = 1, this%gpC%xsz(3)
            rbuffx1(:,:,k) = this%WallMUmatching 
            rbuffx2(:,:,k) = this%WallMVmatching 
        end do                    
    end if
    ! (EYS 07142024) END

    rbuffx1 = rbuffx1*rbuffx1
    rbuffx2 = rbuffx2*rbuffx2
    rbuffx1 = rbuffx1 + rbuffx2

end subroutine  

subroutine getfilteredMatchingVelocity(this, uhatC, vhatC, That)
    class(sgs_igrid), intent(inout), target :: this
    complex(rkind), dimension(this%sp_gpC%ysz(1),this%sp_gpC%ysz(2),this%sp_gpC%ysz(3)), intent(in) :: uhatC, vhatC, That
    !real(rkind), dimension(this%gpC%xsz(1),this%gpC%xsz(2),this%gpC%xsz(3)), intent(in) :: T
    real(rkind), dimension(:,:,:), pointer :: rbuffx1, rbuffx2
    complex(rkind), dimension(:,:,:), pointer :: cbuffy, tauWallH

    cbuffy => this%cbuffyC(:,:,:,1); tauWallH => this%cbuffzC(:,:,:,1)     
    rbuffx1 => this%filteredSpeedSq; rbuffx2 => this%rbuffxC(:,:,:,1)
    
    call transpose_y_to_z(uhatC,tauWallH,this%sp_gpC)
    call this%spectC%SurfaceFilter_ip(tauWallH(:,:,1))
    call transpose_z_to_y(tauWallH,cbuffy, this%sp_gpC)
    call this%spectC%ifft(cbuffy,rbuffx1)
    call transpose_x_to_y(rbuffx1,this%rbuffyC(:,:,:,1),this%gpC)
    call transpose_y_to_z(this%rbuffyC(:,:,:,1),this%rbuffzC(:,:,:,1), this%gpC)
    this%usurf_filt = this%rbuffzC(:,:,1,1) 

    call transpose_y_to_z(vhatC,tauWallH,this%sp_gpC)
    call this%spectC%SurfaceFilter_ip(tauWallH(:,:,1))
    call transpose_z_to_y(tauWallH,cbuffy, this%sp_gpC)
    call this%spectC%ifft(cbuffy,rbuffx2)
    call transpose_x_to_y(rbuffx2,this%rbuffyC(:,:,:,1),this%gpC)
    call transpose_y_to_z(this%rbuffyC(:,:,:,1),this%rbuffzC(:,:,:,1), this%gpC)
    this%vsurf_filt = this%rbuffzC(:,:,1,1) 

    if (this%isStratified) then
        ! Filter for temperature
        call transpose_y_to_z(That,tauWallH,this%sp_gpC)
        call this%spectC%SurfaceFilter_ip(tauWallH(:,:,1))
        call transpose_z_to_y(tauWallH,cbuffy, this%sp_gpC)
        call this%spectC%ifft(cbuffy,rbuffx1)
        call transpose_x_to_y(rbuffx1,this%rbuffyC(:,:,:,1),this%gpC)
        call transpose_y_to_z(this%rbuffyC(:,:,:,1),this%rbuffzC(:,:,:,1), this%gpC)
        this%Tmatch_filt = this%rbuffzC(:,:,1,1) 
        
        ! No filter for temperature
        !call transpose_x_to_y(T,this%rbuffyC(:,:,:,1),this%gpC)
        !call transpose_y_to_z(this%rbuffyC(:,:,:,1),this%rbuffzC(:,:,:,1), this%gpC)
        !this%Tmatch_filt = this%rbuffzC(:,:,1,1) 
    else
        this%Tmatch_filt = 0.d0 
    end if 
end subroutine 

subroutine compute_surface_stress(this)
    class(sgs_igrid), intent(inout) :: this
    integer :: i, j

    ! Compute local wall-quantities at each wall node
    do j = 1,this%gpC%zsz(2)
        do i = 1,this%gpC%zsz(1)
            call this%compute_local_wallmodel(this%usurf_filt(i,j), this%vsurf_filt(i,j), this%Tmatch_filt(i,j), & 
                this%wTheta_surf(i,j), this%ustar_surf(i,j), this%Linv_surf(i,j), this%PsiM_surf(i,j), this%T_surf(i,j))
        end do 
    end do 

    ! Compute stress and heat flux 
    this%rbuffzE(:,:,1,1) = -(this%ustar_surf**2)*(this%usurf_filt)/(sqrt(this%usurf_filt**2 + this%vsurf_filt**2) + 1.d-13)
    call transpose_z_to_y(this%rbuffzE(:,:,:,1), this%rbuffyE(:,:,:,1), this%gpE)
    call transpose_y_to_x(this%rbuffyE(:,:,:,1), this%tauijWM(:,:,:,1), this%gpE)
    
    this%rbuffzE(:,:,1,1) = -(this%ustar_surf**2)*(this%vsurf_filt)/(sqrt(this%usurf_filt**2 + this%vsurf_filt**2) + 1.d-13)
    call transpose_z_to_y(this%rbuffzE(:,:,:,1), this%rbuffyE(:,:,:,1), this%gpE)
    call transpose_y_to_x(this%rbuffyE(:,:,:,1), this%tauijWM(:,:,:,2), this%gpE)

    ! Surface heat flux (horizontally averaged can be avoided) 
    this%wTh_surf = p_sum(sum(this%wTheta_surf))/real(this%gpC%xsz(1)*this%gpC%ysz(2),rkind)
    this%Tsurf = p_sum(sum(this%T_surf))/real(this%gpC%xsz(1)*this%gpC%ysz(2),rkind)

    ! Store horizontally averaged things
    this%ustar       = p_sum(sum(this%ustar_surf))/real(this%gpC%xsz(1)*this%gpC%ysz(2),rkind)
    this%InvObLength = p_sum(sum(this%Linv_surf))/real(this%gpC%xsz(1)*this%gpC%ysz(2),rkind)
end subroutine 

subroutine compute_local_wallmodel(this, ux, uy, Tmn, wTh_surf, ustar, Linv, PsiM, T_surf)
    class(sgs_igrid), intent(inout) :: this
    real(rkind), intent(in) :: ux, uy, Tmn
    real(rkind), intent(out) :: wTh_surf, ustar, Linv, PsiM, T_surf

    real(rkind) :: ustarNew, ustarDiff, dTheta, at
    real(rkind) :: a, b, c, PsiH, wTh, u, xi, xisq
    real(rkind) :: hwm
    integer, parameter :: itermax = 100 
    integer :: idx

    hwm = this%dz/two 
    if (this%isStratified) then
      select case (this%botBC_Temp)
      case(0) ! Dirichlet BC for temperature 
          dTheta = this%Tsurf - Tmn; Linv = zero
          ustarDiff = one; wTh = zero
          a=log(hwm/this%z0); b=beta_h*hwm; c=beta_m*hwm
          PsiM = zero; PsiH = zero; idx = 0; ustar = one; u = sqrt(ux*ux + uy*uy)
          at=log(hwm/this%z0t)

          do while ( (ustarDiff > 1d-12) .and. (idx < itermax))
              ustarNew = u*kappa/(a - PsiM)
              wTh = dTheta*ustarNew*kappa/(at - PsiH) 
              Linv = -kappa*wTh/((this%Fr**2) * this%ThetaRef*ustarNew**3)
              if (this%WallFunctionType == 2) then
                call this%getMO_wallfunction(hwm, Linv, PsiM, PsiH)
              else
                if (Linv .ge. zero) then 
                  ! similarity functions if stable stratification is present
                  PsiM = -c*Linv;         PsiH = -b*Linv; 
                else
                  ! similarity functions if unstable stratification is present
                  xisq = sqrt(one-15.d0*hwm*Linv); xi = sqrt(xisq)
                  PsiM = two*log(half*(one+xi)) + log(half*(one+xisq)) - two*atan(xi) + piby2; 
                  PsiH = two*log(half*(one+xisq));
                endif
              end if 
              ustarDiff = abs((ustarNew - ustar)/ustarNew)
              ustar = ustarNew; idx = idx + 1
          end do 
          wTh_surf = wTh
          T_surf = this%Tsurf
      case(1) ! Homogeneous Neumann BC for temperature
          ! (EYS 07142024) START: ustar calculation with displacement height zd
          if (this%z0_field) then
              ustar = this%Uspmn*kappa/(log((hwm-this%zd)/this%z02))
          else
              ustar = this%Uspmn*kappa/(log(hwm/this%z0))
          endif
          ! (EYS 07142024) END
          Linv = zero
          wTh_surf = zero
          PsiM = zero
          T_surf = Tmn 
      case(2) ! Inhomogeneous Neumann BC for temperature
          Linv = zero; !dTheta = this%Tsurf - this%Tmn;
          ustarDiff = one; wTh = this%wTh_surf
          a=log(hwm/this%z0); b=beta_h*hwm; c=beta_m*hwm
          PsiM = zero; PsiH = zero; idx = 0; ustar = one; u = sqrt(ux*ux + uy*uy) 
          at=log(hwm/this%z0t)
   
          do while ( (ustarDiff > 1d-12) .and. (idx < itermax))
              ustarNew = u*kappa/(a - PsiM)
              Linv = -kappa*wTh/((this%Fr**2) * this%ThetaRef*ustarNew**3)
              if (this%WallFunctionType == 2) then
                call this%getMO_wallfunction(hwm, Linv, PsiM, PsiH)
              else
                if (Linv .ge. zero) then 
                  ! similarity functions if stable stratification is present
                  PsiM = -c*Linv;         PsiH = -b*Linv; 
                else
                  ! similarity functions if unstable stratification is present
                  xisq = sqrt(one-15.d0*hwm*Linv); xi = sqrt(xisq)
                  PsiM = two*log(half*(one+xi)) + log(half*(one+xisq)) - two*atan(xi) + piby2; 
                  PsiH = two*log(half*(one+xisq));
                endif
              end if 
              ustarDiff = abs((ustarNew - ustar)/ustarNew)
              ustar = ustarNew; idx = idx + 1
          end do
          wTh_surf = this%wTh_surf
          T_surf = Tmn + wTh*(at-PsiH)/(ustar*kappa)
      end select
   else
          ustar = sqrt(ux*ux + uy*uy)*kappa/(log(hwm/this%z0))
          Linv = zero
          wTh_surf = zero
          PsiM = zero
          T_surf = Tmn 
    end if
 
   this%T_surf_mean = T_surf !p_sum(sum(T_surf))/real(this%gpC%xsz(1)*this%gpC%ysz(2),rkind)
end subroutine 

subroutine getMO_wallfunction(this, z, Linv, PsiM, PsiH)
    class(sgs_igrid), intent(inout) :: this
    real(rkind), intent(in) :: z, Linv
    real(rkind), intent(out) :: PsiM, PsiH
    real(rkind) :: zL
    real(rkind), parameter :: a = 2.5d0, b = 1.1d0  

    zL = z*Linv

    if (Linv < 0.d0) then
        PsiM = (1.d0 - 15.2d0*zL)**(-0.25d0)
        PsiH = (1.d0 - 15.2d0*zL)**(-0.5d0)
    else
        PsiM = 1.d0 + 6.1d0*(zL + (zL**a) * (1.d0 + zL**a)**(-1.d0 + 1.d0/a) )/(zL + (1.d0 + zL**a)**(1.d0/a))
        PsiH = 1.d0 + 5.3d0*(zL + (zL**b) * (1.d0 + zL**b)**(-1.d0 + 1.d0/b) )/(zL + (1.d0 + zL**b)**(1.d0/b))
    end if 

end subroutine 

subroutine getSurfaceQuantities(this)
    class(sgs_igrid), intent(inout) :: this
    integer :: idx
    integer, parameter :: itermax = 100 
    real(rkind) :: ustarNew, ustarDiff, dTheta, ustar, at
    real(rkind) :: a, b, c, PsiH, PsiM, wTh, u, Linv, xi, xisq
    real(rkind) :: hwm

    hwm = this%dz/two + (this%WM_matchingIndex - 1)*this%dz
    if (this%isStratified) then
      select case (this%botBC_Temp)
      case(0) ! Dirichlet BC for temperature 
          dTheta = this%Tsurf - this%Tmn; Linv = zero
          ustarDiff = one; wTh = zero
          a=log(hwm/this%z0); b=beta_h*hwm; c=beta_m*hwm
          PsiM = zero; PsiH = zero; idx = 0; ustar = one; u = this%Uspmn
          at=log(hwm/this%z0t)

          do while ( (ustarDiff > 1d-12) .and. (idx < itermax))
              ustarNew = u*kappa/(a - PsiM)
              wTh = dTheta*ustarNew*kappa/(at - PsiH) 
              Linv = -kappa*wTh/((this%Fr**2) * this%ThetaRef*ustarNew**3)
              if (Linv .ge. zero) then 
                ! similarity functions if stable stratification is present
                PsiM = -c*Linv;         PsiH = -b*Linv; 
              else
                ! similarity functions if unstable stratification is present
                xisq = sqrt(one-15.d0*hwm*Linv); xi = sqrt(xisq)
                PsiM = two*log(half*(one+xi)) + log(half*(one+xisq)) - two*atan(xi) + piby2; 
                PsiH = two*log(half*(one+xisq));
              endif
              ustarDiff = abs((ustarNew - ustar)/ustarNew)
              ustar = ustarNew; idx = idx + 1
          end do 
          this%ustar = ustar; this%invObLength = Linv; this%wTh_surf = wTh
          this%PsiM = PsiM
      case(1) ! Homogeneous Neumann BC for temperature
          ! (EYS 07142024) START: ustar calculation with displacement height zd
          if (this%z0_field) then
              this%ustar = this%Uspmn*kappa/(log((hwm-this%zd)/this%z02)) 
          else 
              this%ustar = this%Uspmn*kappa/(log(hwm/this%z0))
          endif
          ! (EYS 07142024) END
          
          this%invObLength = zero
          this%wTh_surf = zero
          this%PsiM = zero
      case(2) ! Inhomogeneous Neumann BC for temperature
          Linv = zero; !dTheta = this%Tsurf - this%Tmn;
          ustarDiff = one; wTh = this%wTh_surf
          a=log(hwm/this%z0); b=beta_h*hwm; c=beta_m*hwm
          PsiM = zero; PsiH = zero; idx = 0; ustar = one; u = this%Uspmn
          at=log(hwm/this%z0t)
   
          do while ( (ustarDiff > 1d-12) .and. (idx < itermax))
              ustarNew = u*kappa/(a - PsiM)
              Linv = -kappa*wTh/((this%Fr**2) * this%ThetaRef*ustarNew**3)
              if (Linv .ge. zero) then 
                ! similarity functions if stable stratification is present
                PsiM = -c*Linv;         PsiH = -b*Linv; 
              else
                ! similarity functions if unstable stratification is present
                xisq = sqrt(one-15.d0*hwm*Linv); xi = sqrt(xisq)
                PsiM = two*log(half*(one+xi)) + log(half*(one+xisq)) - two*atan(xi) + piby2; 
                PsiH = two*log(half*(one+xisq));
              endif
              ustarDiff = abs((ustarNew - ustar)/ustarNew)
              ustar = ustarNew; idx = idx + 1
          end do 
          this%ustar = ustar; this%invObLength = Linv; 
          this%Tsurf = this%Tmn + wTh*(at-PsiH)/(ustar*kappa)
          this%PsiM = PsiM
      end select
   else
          this%ustar = this%Uspmn*kappa/(log(hwm/this%z0))
          this%invObLength = zero
          this%wTh_surf = zero
          this%PsiM = zero
    end if 
end subroutine
