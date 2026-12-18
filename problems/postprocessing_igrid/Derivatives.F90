module derivatives_mod
    use mpi
    use iso_fortran_env, only: int64
    use exits,          only: message, gracefulExit
    use constants,      only: one, two, zero, half
    use kind_parameters,only: rkind, clen
    use PadeDerOps,     only: Pade6stagg
    use spectralMod,    only: spectral
    use decomp_2d
    use decomp_2d_io
    implicit none

    integer :: myrank, nprocs
    character(len=clen) :: inputdir, outputdir
    character(len=clen) :: mapfile = ''   ! list of "filename, (x,y,z)" lines; see read_derivative_file_list
    integer :: nx, ny, nz, prow=0, pcol=0
    real(rkind) :: Lx, Ly, Lz
    integer :: bottom_BC=0, top_BC=0      ! default z parities; a map line can override them with bc=(b,t)
    integer :: NumericalSchemeVert=1

    ! Physical and spectral decompositions of both grids. Pade6stagg needs all
    ! four; the spectral ones are identical to what spectral%init builds.
    type(decomp_info), target :: gpC, gpE, spgC, spgE

    ! A full spectral object (FFT plans, wavenumbers, dealias filter, FFT work
    ! arrays) exists only while files on its grid are being processed.
    type(spectral),    target :: spectC, spectE
    type(Pade6stagg)          :: Pade6opZ

    ! The grid currently being processed
    type(spectral),    pointer :: spect => null()
    type(decomp_info), pointer :: gp => null()      ! physical decomposition
    type(decomp_info), pointer :: sp_gp => null()   ! spectral decomposition

    ! Physical fields (X-pencil) of the current grid
    real(rkind), allocatable :: field(:,:,:), deriv(:,:,:)

    ! Spectral work arrays (Y-pencil): fhat holds the forward FFT of the
    ! current field, reused by every derivative of that field; chat is scratch.
    complex(rkind), allocatable :: fhat(:,:,:), chat(:,:,:)

    ! Z-pencil work arrays: allocated only if a z-derivative is requested
    complex(rkind), allocatable :: czC1(:,:,:), czC2(:,:,:), czE(:,:,:)

contains

    subroutine assert_no_unit_thickness(gp, label)
        type(decomp_info), intent(in) :: gp
        character(len=*), intent(in)  :: label

        if ( gp%xsz(1)==1 .or. gp%xsz(2)==1 .or. gp%xsz(3)==1 .or. &
             gp%ysz(1)==1 .or. gp%ysz(2)==1 .or. gp%ysz(3)==1 .or. &
             gp%zsz(1)==1 .or. gp%zsz(2)==1 .or. gp%zsz(3)==1 ) then
            call message(0, "Warning: unit-thickness pencil detected in "//trim(label), 9100)
        end if
    end subroutine assert_no_unit_thickness

    !-----------------------------------------------------------------
    ! All derivatives act on fhat (the cached FFT of the loaded field)
    !-----------------------------------------------------------------
    subroutine ddx(dfdx)
        real(rkind), intent(out) :: dfdx(:,:,:)

        call spect%mtimes_ik1_oop(fhat, chat)
        call spect%dealias(chat)
        call spect%ifft(chat, dfdx)
    end subroutine ddx

    subroutine ddy(dfdy)
        real(rkind), intent(out) :: dfdy(:,:,:)

        call spect%mtimes_ik2_oop(fhat, chat)
        call spect%dealias(chat)
        call spect%ifft(chat, dfdy)
    end subroutine ddy

    subroutine ddz_Cell(dfdz, n1, n2)
        real(rkind), intent(out) :: dfdz(:,:,:)
        integer, intent(in) :: n1, n2

        call transpose_y_to_z(fhat, czC1, spgC)
        call Pade6opZ%ddz_C2C(czC1, czC2, n1, n2)
        call transpose_z_to_y(czC2, chat, spgC)
        call spect%dealias(chat)
        call spect%ifft(chat, dfdz)
    end subroutine ddz_Cell

    subroutine ddz_Edge(dfdz, n1, n2, n3, n4)
        real(rkind), intent(out) :: dfdz(:,:,:)
        integer, intent(in) :: n1, n2, n3, n4

        call transpose_y_to_z(fhat, czE, spgE)
        call Pade6opZ%ddz_E2C(czE, czC1, n1, n2)
        call Pade6opZ%interpz_C2E(czC1, czE, n3, n4)
        call transpose_z_to_y(czE, chat, spgE)
        call spect%dealias(chat)
        call spect%ifft(chat, dfdz)
    end subroutine ddz_Edge

    !-----------------------------------------------------------------
    ! Parse a list of derivative directions such as "x", "xz", "(x,y,z)"
    ! or "( z , x )". Spaces, commas and parentheses are ignored; every
    ! other character must be x, y or z (either case). Repeats are dropped.
    ! On return, axes holds the directions in the order given (e.g. "zx ")
    ! and naxes their count; naxes = -1 flags an invalid character.
    !-----------------------------------------------------------------
    subroutine parse_axes(str, axes, naxes)
        character(len=*), intent(in)  :: str
        character(len=3), intent(out) :: axes
        integer,          intent(out) :: naxes

        integer :: k
        character(len=1) :: c

        axes  = ''
        naxes = 0
        do k = 1, len_trim(str)
            c = str(k:k)
            select case (c)
            case (' ', ',', '(', ')', achar(9))
                cycle
            case ('X'); c = 'x'
            case ('Y'); c = 'y'
            case ('Z'); c = 'z'
            end select
            if (.not. any(c == ['x', 'y', 'z'])) then
                naxes = -1
                return
            end if
            if (index(axes, c) > 0) cycle
            naxes = naxes + 1
            axes(naxes:naxes) = c
        end do
    end subroutine parse_axes

    !-----------------------------------------------------------------
    ! Map file: one input file per line, the directions to differentiate
    ! it in, and two optional keywords (in either order):
    !     grid=edge     the field lives on the nz+1 edge points (e.g. w);
    !                   default is grid=cell (nz cell centres)
    !     bc=(b,t)      z boundary parities; default bottom_BC/top_BC
    ! e.g.
    !     u.out, (x,y,z), bc=(0,1)
    !     w.out, (x,y,z), grid=edge, bc=(-1,-1)
    ! Blank lines and lines starting with '#' or '!' are ignored. Filenames
    ! may not contain commas. A malformed line is skipped with a warning
    ! naming the line and the problem; the other lines still run.
    ! On return, lines(i) is the map line number of entry i, and nbad the
    ! number of malformed lines skipped.
    !-----------------------------------------------------------------
    subroutine read_derivative_file_list(filepath, filenames, deriv_axes, is_edge, bcb, bct, lines, nitems, nbad)
        character(len=*), intent(in) :: filepath
        character(len=1024), allocatable, intent(out) :: filenames(:)
        character(len=3),    allocatable, intent(out) :: deriv_axes(:)
        logical,             allocatable, intent(out) :: is_edge(:)
        integer,             allocatable, intent(out) :: bcb(:), bct(:), lines(:)
        integer, intent(out) :: nitems, nbad

        integer :: unit, ios, pass, i, lineno, b, t
        character(len=1024) :: line, fname, why, msg
        character(len=3)    :: axes
        logical :: edge

        nitems = 0
        nbad   = 0

        ! Pass 1 counts the good entries and warns about bad ones, pass 2 stores
        do pass = 1, 2
            open(newunit=unit, file=trim(filepath), status='old', action='read', iostat=ios)
            if (ios /= 0) call gracefulExit("Could not open map file "//trim(filepath), 1001)

            i = 0
            lineno = 0
            do
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0) exit
                lineno = lineno + 1

                line = adjustl(line)
                if (len_trim(line) == 0) cycle
                if (line(1:1) == '#' .or. line(1:1) == '!') cycle

                if (.not. parse_map_line(line, fname, axes, edge, b, t, why)) then
                    if (pass == 1) then
                        nbad = nbad + 1
                        write(msg, '(A,I0,A)') "WARNING: skipping map line ", lineno, &
                            " ("//trim(line)//"): "//trim(why)//"."
                        ! rank 0 only: the map is parsed before decomp_2d (and message's rank check) is set up
                        if (myrank == 0) call message(0, trim(msg))
                    end if
                    cycle
                end if

                i = i + 1
                if (pass == 2) then
                    filenames(i)  = fname
                    deriv_axes(i) = axes
                    is_edge(i)    = edge
                    bcb(i)   = b
                    bct(i)   = t
                    lines(i) = lineno
                end if
            end do
            close(unit)

            if (pass == 1) then
                nitems = i
                allocate(filenames(nitems), deriv_axes(nitems), is_edge(nitems), bcb(nitems), bct(nitems), lines(nitems))
                if (nitems == 0) return
            end if
        end do

    end subroutine read_derivative_file_list

    !-----------------------------------------------------------------
    ! Parse one non-blank, non-comment map line. Returns .false. with a
    ! human-readable reason in why if the line is malformed.
    !-----------------------------------------------------------------
    logical function parse_map_line(line, fname, axes, edge, b, t, why) result(good)
        character(len=*), intent(in)  :: line
        character(len=*), intent(out) :: fname, why
        character(len=3), intent(out) :: axes
        logical,          intent(out) :: edge
        integer,          intent(out) :: b, t

        integer :: k, ios, comma_pos, bc_pos, grid_pos, axes_end, naxes
        character(len=1024) :: rest, val

        good  = .false.
        fname = ''
        axes  = ''
        why   = ''
        edge  = .false.
        b = bottom_BC
        t = top_BC

        comma_pos = index(line, ',')
        if (comma_pos == 0) then
            why = "no comma after the filename; expected 'filename, (x,y,z) [, grid=edge] [, bc=(b,t)]'"
            return
        else if (comma_pos == 1) then
            why = "missing filename before the first comma"
            return
        end if
        fname = trim(line(:comma_pos-1))

        ! Everything after the filename, lower-cased (filenames keep their case)
        rest = line(comma_pos+1:)
        do k = 1, len_trim(rest)
            if (rest(k:k) >= 'A' .and. rest(k:k) <= 'Z') rest(k:k) = achar(iachar(rest(k:k)) + 32)
        end do

        ! Directions come first; the keywords, if any, follow
        bc_pos   = index(rest, 'bc')
        grid_pos = index(rest, 'grid')
        axes_end = len_trim(rest)
        if (bc_pos   > 0) axes_end = min(axes_end, bc_pos - 1)
        if (grid_pos > 0) axes_end = min(axes_end, grid_pos - 1)

        if (grid_pos > 0) then
            val = keyword_value(rest, grid_pos + 4, bc_pos)
            select case (trim(val))
            case ('edge'); edge = .true.
            case ('cell'); edge = .false.
            case default
                why = "bad grid entry; use grid=cell or grid=edge"
                return
            end select
        end if

        if (bc_pos > 0) then
            val = keyword_value(rest, bc_pos + 2, grid_pos)
            do k = 1, len_trim(val)
                if (val(k:k) == '(' .or. val(k:k) == ')') val(k:k) = ' '
            end do
            read(val, *, iostat=ios) b, t
            if (ios /= 0 .or. .not. any(b == [-1, 0, 1]) .or. .not. any(t == [-1, 0, 1])) then
                why = "bad bc entry; use bc=(bottom,top) with each of -1, 0 or 1"
                return
            end if
        end if

        if (axes_end < 1) then
            why = "no derivative directions; list one or more of x, y, z before any keyword"
            return
        end if
        k = index(rest(:axes_end), '=')
        if (k > 0) then
            ! the keyword is the word just before '='
            val = rest(:k-1)
            do while (len_trim(val) > 0)
                ios = scan(trim(val), ' ,()', back=.true.)
                if (ios /= len_trim(val)) exit
                val(ios:ios) = ' '
            end do
            ios = scan(trim(val), ' ,()', back=.true.)
            why = "unknown keyword '"//trim(val(ios+1:))//"='; only grid= and bc= are recognised"
            return
        end if
        call parse_axes(rest(:axes_end), axes, naxes)
        if (naxes == -1) then
            why = "bad derivative direction in '"//trim(adjustl(rest(:axes_end)))//"'; use x, y or z"
            return
        else if (naxes == 0) then
            why = "no derivative directions; list one or more of x, y, z"
            return
        end if

        good = .true.
    end function parse_map_line

    !-----------------------------------------------------------------
    ! Value of a "key=value" entry whose key ends just before position
    ! vstart: the text after '=' up to the other keyword (at other_pos,
    ! if it comes later) or the end of the line, with the separating
    ! commas and blanks trimmed. Returns '' if there is no '='.
    !-----------------------------------------------------------------
    function keyword_value(rest, vstart, other_pos) result(val)
        character(len=*), intent(in) :: rest
        integer,          intent(in) :: vstart, other_pos
        character(len=1024) :: val
        integer :: vend, k

        val = ''
        vend = len_trim(rest)
        if (other_pos > vstart) vend = other_pos - 1
        if (vend < vstart) return
        val = adjustl(rest(vstart:vend))
        if (val(1:1) /= '=') then
            val = ''
            return
        end if
        val = adjustl(val(2:))
        ! drop a trailing separator comma before the next keyword
        k = len_trim(val)
        if (k > 0) then
            if (val(k:k) == ',') val(k:k) = ' '
        end if
        val = adjustl(val)
    end function keyword_value

    !-----------------------------------------------------------------
    ! Check that every file exists and that its size matches its grid
    ! (nx*ny*nz values on cells, nx*ny*(nz+1) on edges). A file that
    ! fails is skipped with a message saying why; the rest still run.
    ! Rank 0 does the checks and broadcasts the result, to keep metadata
    ! requests off the file system at large core counts.
    !-----------------------------------------------------------------
    subroutine check_files(files, is_edge, lines, ok)
        character(len=*), intent(in)  :: files(:)
        logical,          intent(in)  :: is_edge(:)
        integer,          intent(in)  :: lines(:)   ! map line numbers, for messages
        logical,          intent(out) :: ok(:)

        integer(int64) :: fsize, plane, nlev
        integer, allocatable :: iok(:)
        logical :: exists
        integer :: i, ierr, nexp
        character(len=4)    :: gname
        character(len=2048) :: msg, why

        allocate(iok(size(files)))
        if (nrank == 0) then
            plane = int(nx,int64)*int(ny,int64)*int(storage_size(1._rkind)/8,int64)   ! bytes per z level
            do i = 1, size(files)
                iok(i) = 0
                if (is_edge(i)) then
                    nexp = nz + 1; gname = 'edge'
                else
                    nexp = nz;     gname = 'cell'
                end if

                inquire(file=trim(inputdir)//"/"//trim(files(i)), exist=exists, size=fsize)
                if (.not. exists) then
                    why = "file not found"
                else if (mod(fsize, plane) /= 0) then
                    write(why, '(A,I0,A,I0,A,I0,A)') "size ", fsize, " bytes is not a whole number of ", &
                        nx, "x", ny, " planes; check nx, ny and that the file holds raw real(rkind) data"
                else
                    nlev = fsize/plane
                    if (nlev == nexp) then
                        iok(i) = 1
                    else if (is_edge(i) .and. nlev == nz) then
                        write(why, '(A,I0,A,I0,A)') "it has ", nlev, " z levels but an edge file needs nz+1 = ", nexp, &
                            ". If it is a cell field, drop grid=edge; if nz in the input is the edge count,"// &
                            " set it to the number of cell centres instead"
                    else if (.not. is_edge(i) .and. nlev == nz+1) then
                        write(why, '(A,I0,A,I0,A)') "it has ", nlev, " z levels (nz+1) but a cell file needs nz = ", nexp, &
                            ". If it is an edge field (e.g. w), add grid=edge to its line"
                    else if (.not. is_edge(i) .and. nlev == nz-1) then
                        write(why, '(A,I0,A,I0,A)') "it has ", nlev, " z levels but a cell file needs nz = ", nexp, &
                            ". nz in the input looks like the edge count; set it to the number of cell centres"
                    else
                        write(why, '(A,I0,A,A,A,I0)') "it has ", nlev, " z levels but a ", gname, " file needs ", nexp
                    end if
                end if

                if (iok(i) == 0) then
                    write(msg, '(A,I0,A)') "WARNING: skipping map line ", lines(i), " ("//trim(inputdir)//"/"// &
                        trim(files(i))//", "//gname//" grid): "//trim(why)//"."
                    call message(0, trim(msg))
                end if
            end do
        end if
        call MPI_Bcast(iok, size(files), MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        ok = iok == 1
        deallocate(iok)
    end subroutine check_files

    !-----------------------------------------------------------------
    ! Process every map entry on one grid. The grid's spectral object and
    ! buffers live only for the duration of this call, so peak memory is
    ! that of one grid even when the map mixes cell and edge files.
    !-----------------------------------------------------------------
    subroutine process_grid(edge, sel, files, deriv_axes, bcb, bct, dx, dy, dz)
        logical,          intent(in) :: edge     ! which grid sel refers to
        logical,          intent(in) :: sel(:)   ! entries to process: on this grid and passing check_files
        character(len=*), intent(in) :: files(:), deriv_axes(:)
        integer,          intent(in) :: bcb(:), bct(:)
        real(rkind),      intent(in) :: dx, dy, dz

        integer :: i, j, nz_grid
        logical :: need_z
        character(len=3)    :: tag
        character(len=clen) :: tmpname, outfile

        if (.not. any(sel)) return

        need_z = .false.
        do i = 1, size(files)
            if (sel(i) .and. index(deriv_axes(i), 'z') > 0) need_z = .true.
        end do

        if (edge) then
            call message(1, 'Processing edge-grid files')
            spect => spectE; gp => gpE; sp_gp => spgE; nz_grid = nz + 1
        else
            call message(1, 'Processing cell-grid files')
            spect => spectC; gp => gpC; sp_gp => spgC; nz_grid = nz
        end if

        ! The 3/2-padded buffers used by dealiasedMult/Div/Square are never needed here.
        ! FFTW_EXHAUSTIVE planning (the default) can cost more than the handful of
        ! transforms done per file, so use the cheaper FFTW_MEASURE plans.
        call spect%init("x", nx, ny, nz_grid, dx,dy,dz, "FOUR",'2/3rd', dimTransform=2, fixOddball=.false., &
                        exhaustiveFFT=.false., init_periodicInZ=.false., allocDealiasBuffers=.false.)

        allocate(field(gp%xsz(1), gp%xsz(2), gp%xsz(3)))
        allocate(deriv(gp%xsz(1), gp%xsz(2), gp%xsz(3)))
        allocate(fhat(sp_gp%ysz(1), sp_gp%ysz(2), sp_gp%ysz(3)))
        allocate(chat(sp_gp%ysz(1), sp_gp%ysz(2), sp_gp%ysz(3)))
        if (need_z) then
            allocate(czC1(spgC%zsz(1), spgC%zsz(2), spgC%zsz(3)))
            if (edge) then
                allocate(czE (spgE%zsz(1), spgE%zsz(2), spgE%zsz(3)))
            else
                allocate(czC2(spgC%zsz(1), spgC%zsz(2), spgC%zsz(3)))
            end if
        end if

        ! Each entry is read and forward-transformed once; all of its requested
        ! derivatives are then taken from the cached spectrum (fhat).
        do i = 1, size(files)
            if (.not. sel(i)) cycle

            tmpname = trim(inputdir)//"/"//trim(files(i))
            call message(1, 'Reading '//trim(tmpname))
            call decomp_2d_read_one(1, field, trim(tmpname), gp)
            call spect%fft(field, fhat)

            do j = 1, len_trim(deriv_axes(i))
                select case (deriv_axes(i)(j:j))
                case ("x")
                    call ddx(deriv)
                    tag = "ddx"
                case ("y")
                    call ddy(deriv)
                    tag = "ddy"
                case ("z")
                    if (edge) then
                        call ddz_Edge(deriv, bcb(i), bct(i), 0, 0)
                    else
                        call ddz_Cell(deriv, bcb(i), bct(i))
                    end if
                    tag = "ddz"
                case default
                    call gracefulExit("Invalid derivative axis. Must be 'x', 'y', or 'z'.", 103)
                end select

                outfile = trim(outputdir)//"/"//trim(tag)//"_"//trim(files(i))
                call message(1, 'Writing '//trim(outfile))
                call decomp_2d_write_one(1, deriv, trim(outfile), gp)
            end do
        end do

        deallocate(field, deriv, fhat, chat)
        if (allocated(czC1)) deallocate(czC1)
        if (allocated(czC2)) deallocate(czC2)
        if (allocated(czE))  deallocate(czE)
        call spect%destroy()
        nullify(spect, gp, sp_gp)
    end subroutine process_grid

end module derivatives_mod


program derivatives
    use derivatives_mod
    implicit none

    integer :: ierr, ioUnit, ios
    real(rkind) :: dx, dy, dz
    character(len=clen) :: inputfile
    character(len=1024), allocatable :: files(:)
    character(len=3),    allocatable :: deriv_axes(:)   ! directions per file, e.g. "xyz"
    integer,             allocatable :: bcb(:), bct(:)  ! z parities per file (bottom, top)
    logical,             allocatable :: is_edge(:)      ! grid=edge given on the map line
    logical,             allocatable :: ok(:)           ! file exists and its size matches its grid
    integer,             allocatable :: lines(:)        ! map line number of each entry
    integer :: nitems, nbad, i
    logical :: need_z
    character(len=256) :: summary

    namelist /INPUT/ inputdir, outputdir, nx, ny, nz, Lx, Ly, Lz, prow, pcol, &
                     mapfile, bottom_BC, top_BC, NumericalSchemeVert

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, myrank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)
    call GETARG(1, inputfile)

    open(newunit=ioUnit, file=trim(inputfile), form='FORMATTED', status='old', iostat=ios)
    if (ios /= 0) call gracefulExit("Could not open input file "//trim(inputfile), 100)
    read(unit=ioUnit, NML=INPUT, iostat=ios)
    close(ioUnit)
    if (ios /= 0) call gracefulExit("Could not read the INPUT namelist in "//trim(inputfile)// &
        ". Note: filename, derivative_type and is_staggered were removed; files, directions,"// &
        " grid=edge and BCs go in mapfile.", 100)

    if (mod(nx,2) /= 0) call gracefulExit("nx must be even.", 101)
    if (mod(ny,2) /= 0) call gracefulExit("ny must be even.", 102)

    ! Read and validate the work list before any expensive initialization
    if (len_trim(mapfile) == 0) call gracefulExit("mapfile must be set in the INPUT namelist.", 104)
    ! rank 0 only: decomp_2d (and message's rank check) is not set up yet
    if (myrank == 0) call message(1, 'Using map file: '//trim(mapfile))
    call read_derivative_file_list(trim(mapfile), files, deriv_axes, is_edge, bcb, bct, lines, nitems, nbad)
    if (nitems == 0) then
        if (nbad > 0) then
            write(summary, '(A,I0,A)') "Map file "//trim(mapfile)//" has no usable lines (", nbad, &
                " malformed; see warnings above)."
        else
            summary = "Map file "//trim(mapfile)//" lists no files."
        end if
        call gracefulExit(trim(summary), 105)
    end if

    dx = Lx/real(nx,rkind); dy = Ly/real(ny,rkind); dz = Lz/real(nz,rkind)

    call decomp_2d_init(nx, ny, nz, prow, pcol)
    call decomp_info_init(nx, ny, nz,   gpC)
    call decomp_info_init(nx, ny, nz+1, gpE)
    call decomp_info_init(nx/2+1, ny, nz,   spgC)
    call decomp_info_init(nx/2+1, ny, nz+1, spgE)

    call assert_no_unit_thickness(gpC, "gpC")
    call assert_no_unit_thickness(gpE, "gpE")

    ! Missing or wrong-sized files are reported and skipped; the rest run
    allocate(ok(nitems))
    call check_files(files, is_edge, lines, ok)

    need_z = .false.
    do i = 1, nitems
        if (ok(i) .and. index(deriv_axes(i), 'z') > 0) need_z = .true.
    end do
    if (need_z) call Pade6opZ%init(gpC, spgC, gpE, spgE, dz, NumericalSchemeVert, .false.)

    ! Cell-grid files first, then edge-grid files (outputs are independent)
    call process_grid(.false., ok .and. .not. is_edge, files, deriv_axes, bcb, bct, dx, dy, dz)
    call process_grid(.true.,  ok .and. is_edge,       files, deriv_axes, bcb, bct, dx, dy, dz)

    ! Summary: entries processed, plus every skipped line and why (see warnings above)
    write(summary, '(A,I0,A,I0,A)') "Done: processed ", count(ok), " of ", nitems + nbad, " map lines"
    if (all(ok) .and. nbad == 0) then
        call message(0, trim(summary)//".")
    else
        write(summary, '(A,A,I0,A,I0,A)') trim(summary), "; skipped ", nbad, " malformed and ", &
            count(.not. ok), " with a missing or wrong-sized file (see warnings above)."
        call message(0, trim(summary))
        do i = 1, nitems
            if (.not. ok(i)) then
                write(summary, '(A,I0,A)') "line ", lines(i), ": "//trim(files(i))
                call message(1, trim(summary))
            end if
        end do
    end if

    ! Cleanup
    if (need_z) call Pade6opZ%destroy()
    call decomp_info_finalize(spgC)
    call decomp_info_finalize(spgE)
    call decomp_info_finalize(gpC)
    call decomp_info_finalize(gpE)
    call decomp_2d_finalize()
    call MPI_Finalize(ierr)

end program derivatives
