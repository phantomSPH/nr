!--------------------------------------------------------------------------!
! NR code — evolution of a black-hole binary in vacuum
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
program nr
!
! Evolves a quasi-circular black-hole binary from Bowen-York puncture data
! with moving punctures and box-in-box refinement that follows them, and
! writes:
!
!  - <prefix>.ev, every root step: time, puncture positions and
!    separation, constraint norms and, for each extraction radius r,
!    r Psi4_22, the radiated energy and angular momentum fluxes and their
!    time integrals;
!  - <prefix>.adm: ADM mass and angular momentum at each extraction radius
!    at the start (and at the end) of the run;
!  - slices of the 4-metric on nested boxes every dtslice, for a host code
!    that evolves matter in this spacetime (see slice_io);
!  - snapshots <prefix>_00000, <prefix>_00001, ... every dtdump in the
!    Phantom dump format (see amr_dump), with the grid nodes as particles
!    (the evolved variables, r Psi4, curvature invariants and constraints)
!    and the punctures as sink particles, for splash, from which the run
!    can be restarted.
!
! As in Phantom, the infile names the snapshot to start from (dumpfile)
! and is rewritten after each snapshot with dumpfile set to that snapshot,
! so that running nr on the same infile again continues the run; with
! dumpfile = none the run starts from puncture initial data.
!
! The binary has total mass mtot (the sum of the puncture masses), mass
! ratio q = m2/m1 <= 1, coordinate separation sep along x about the origin
! and tangential momenta along +-y (from 2PN unless ptan > 0), so that the
! orbital angular momentum points along +z.
!
! :References: None
!
! :Owner: NR developers
!
! :Usage: nr infile
!         (writes a default infile if it does not exist)
!
! :Dependencies: kinds, nr_api, nr_options, puncture_data, gw_extract,
!                slice_io, infile_utils, omp_lib
!
! When restarted, the time series of the original run is truncated at
! the time of the snapshot and continued.
!
 use kinds, only: dp
 use nr_api, only: nr_init_punctures, nr_evolve_to, nr_time, nr_constraints, nr_puncture_position, &
      nr_psi4, nr_adm_integrands, nr_write_options, nr_read_options, nr_adm_at, nr_nblocks, &
      nr_timers, ntime_nr, nr_write_dump, nr_restart_from_dump
 use omp_lib, only: omp_get_wtime
 use nr_options, only: amr_maxlevel, amr_blocksize
 use puncture_data, only: pn_circular_momentum
 use gw_extract, only: gw_sphere, gw_sphere_init, gw_sphere_update, gw_sphere_adm, gw_sphere_mode22, &
      gw_sphere_pack, gw_sphere_unpack
 use slice_io, only: slice_spec, slice_write
 use infile_utils, only: inopts, write_inopt, read_inopt, open_db_from_file, close_db
 implicit none

 integer, parameter :: maxrad = 4
 ! binary
 real(dp) :: mtot = 1._dp, q = 1._dp, sep = 10._dp, ptan = 0._dp
 ! level whose spacing fixes the puncture positions (see binary_setup)
 integer :: snap_level = 6
 ! root grid: nodes per dimension and spacing
 integer :: nroot = 96
 real(dp) :: dxroot = 4._dp
 ! run and output
 real(dp) :: tmax = 1500._dp, dtslice = 0._dp, dtdump = 50._dp
 integer :: nrad = 2, nth = 16, nph = 32
 real(dp) :: rext(maxrad) = [40._dp, 60._dp, 80._dp, 100._dp], tjunk = 50._dp
 ! snapshot to start from (none = puncture initial data)
 character(len=130) :: dumpfile = 'none'
 ! slices: boxes of nslice nodes per dimension and half-widths wslice
 type(slice_spec) :: slices
 character(len=120) :: infile, prefix
 type(gw_sphere) :: spheres(maxrad)
 real(dp) :: x(3, 2), p(3, 2), s(3, 2), madm(2), origin(3), dx(3), t, tslice, tdump
 real(dp) :: times(ntime_nr), times_old(ntime_nr), tdiag, twall
 ! wall-clock time of the constraint norms at the last output
 real(dp) :: tcon = 0._dp
 integer :: ierr, i, iev, islice, idump

 call get_command_argument(1, infile)
 if (len_trim(infile) == 0) then
    write(*,'(a)') ' usage: nr infile'
    stop 1
 endif
 call read_infile(infile, ierr)
 if (ierr /= 0) stop 1
 prefix = infile(1:index(infile, '.', back=.true.) - 1)
 if (len_trim(prefix) == 0) prefix = trim(infile)

 do i = 1, nrad
    call gw_sphere_init(spheres(i), rext(i), nth, nph, rext(i) + tjunk)
 enddo
 if (trim(dumpfile) /= 'none') then
    call restart(dumpfile)
 else
    ! punctures on the x axis about the origin; the root grid is centred on
    ! the origin, so every level is symmetric under z -> -z and (x,y) -> (-x,-y),
    ! and the punctures are moved to midway between finest-level nodes in x so
    ! that no puncture lies on a node of any level
    call binary_setup(x, p, s, madm)
    dx = dxroot
    origin = -0.5_dp*(nroot - 1)*dxroot
    call nr_init_punctures([nroot, nroot, nroot], origin, dx, 0._dp, 2, x, p, s, madm, ierr)
    if (ierr /= 0) then
       write(*,'(a,i0)') ' ERROR: puncture initial data failed, ierr = ', ierr
       stop 1
    endif
    call write_adm(trim(prefix)//'.adm', 'initial')
    open(newunit=iev, file=trim(prefix)//'.ev', status='replace')
    call write_ev_header(iev)
    islice = 0
    tslice = 0._dp
    idump = 0
    tdump = 0._dp
    t = nr_time()
    call write_ev(iev)
    call write_dump()
 endif
 call nr_timers(times_old)
 do while (t < tmax - 1.e-10_dp)
    ! one full Courant step of the root grid, then the diagnostics
    call nr_evolve_to(tmax, maxsteps=1)
    t = nr_time()
    twall = omp_get_wtime()
    call write_ev(iev)
    if (dtslice > 0._dp .and. t >= tslice - 1.e-10_dp) then
       call slice_write(slices, trim(prefix), islice, t, x_punc(), nr_adm_at, ierr)
       islice = islice + 1
       tslice = tslice + dtslice
    endif
    call write_dump()
    tdiag = omp_get_wtime() - twall
    call nr_timers(times)
    call write_timing(times - times_old, tdiag)
    times_old = times
 enddo
 close(iev)
 call write_adm(trim(prefix)//'.adm', 'final')

contains

!----------------------------------------------------------------
!+
!  Write a snapshot if t has reached the time of the next one, with the
!  state of the output and of the wave extraction for restarts
!+
!----------------------------------------------------------------
subroutine write_dump()
 character(len=len(prefix)+6) :: filename
 integer :: ierr1

 if (dtdump <= 0._dp .or. t < tdump - 1.e-10_dp) return
 write(filename,'(a,a,i5.5)') trim(prefix), '_', idump
 idump = idump + 1
 tdump = tdump + dtdump*(floor((t - tdump)/dtdump + 1.e-10_dp) + 1)
 call nr_write_dump(trim(filename), ierr1, aux=run_state())
 if (ierr1 /= 0) then
    write(*,'(a,a,a,i0)') ' WARNING: error writing ', trim(filename), ', ierr = ', ierr1
 else
    write(*,'(a,a)') ' wrote ', trim(filename)
    ! the next run on this infile continues from this snapshot
    dumpfile = filename
    call write_infile(infile)
 endif

end subroutine write_dump

!----------------------------------------------------------------
!+
!  Times and counters of the outputs, then the running time integrals
!  on each extraction sphere, as an array of reals
!+
!----------------------------------------------------------------
function run_state() result(a)
 real(dp), allocatable :: a(:)
 integer :: k

 a = [tslice, real(islice, dp), tdump, real(idump, dp)]
 do k = 1, nrad
    a = [a, gw_sphere_pack(spheres(k))]
 enddo

end function run_state

!----------------------------------------------------------------
!+
!  Continue a run from a snapshot: the grid, the state, the output
!  times and the wave extraction, with the time series truncated at
!  the time of the snapshot
!+
!----------------------------------------------------------------
subroutine restart(dumpfile)
 character(len=*), intent(in) :: dumpfile
 real(dp), allocatable :: a(:)
 integer :: k, i0, n, ierr1
 integer, parameter :: nhead = 4

 call nr_restart_from_dump(trim(dumpfile), a, ierr1)
 n = 7 + 6*nth*nph
 if (ierr1 == 0 .and. size(a) /= nhead + nrad*n) ierr1 = 10
 if (ierr1 /= 0) then
    write(*,'(a,a,a,i0)') ' ERROR: cannot restart from ', trim(dumpfile), ', ierr = ', ierr1
    stop 1
 endif
 tslice = a(1)
 islice = nint(a(2))
 tdump = a(3)
 idump = nint(a(4))
 do k = 1, nrad
    i0 = nhead + (k - 1)*n
    call gw_sphere_unpack(spheres(k), a(i0+1:i0+n), ierr1)
 enddo
 t = nr_time()
 call truncate_ev(trim(prefix)//'.ev', t)
 open(newunit=iev, file=trim(prefix)//'.ev', position='append')

end subroutine restart

!----------------------------------------------------------------
!+
!  Remove the lines of a time series after time t (keeping comments)
!+
!----------------------------------------------------------------
subroutine truncate_ev(filename, t)
 character(len=*), intent(in) :: filename
 real(dp), intent(in) :: t
 character(len=4096), allocatable :: lines(:)
 character(len=4096) :: line
 real(dp) :: ti
 integer :: iu, ios, n, i, nkeep

 n = 0
 open(newunit=iu, file=filename, status='old', iostat=ios)
 if (ios /= 0) return
 do
    read(iu, '(a)', iostat=ios) line
    if (ios /= 0) exit
    n = n + 1
 enddo
 allocate(lines(n))
 rewind(iu)
 nkeep = 0
 do i = 1, n
    read(iu, '(a)') line
    if (line(1:1) /= '#') then
       read(line, *, iostat=ios) ti
       if (ios == 0 .and. ti > t + 1.e-8_dp) exit
    endif
    nkeep = nkeep + 1
    lines(nkeep) = line
 enddo
 close(iu)
 open(newunit=iu, file=filename, status='replace')
 do i = 1, nkeep
    write(iu, '(a)') trim(lines(i))
 enddo
 close(iu)

end subroutine truncate_ev

!----------------------------------------------------------------
!+
!  Positions, momenta, spins and masses of the punctures
!+
!----------------------------------------------------------------
subroutine binary_setup(x, p, s, madm)
 real(dp), intent(out) :: x(3, 2), p(3, 2), s(3, 2), madm(2)
 real(dp) :: pt, hsnap, d

 madm = [mtot/(1._dp + q), mtot*q/(1._dp + q)]
 ! centre of mass at the origin, each puncture then moved to the nearest
 ! point a third of a cell from the nodes of level snap_level (or of the
 ! finest level if coarser), so that the initial positions do not change
 ! when finer levels are added
 hsnap = dxroot/2._dp**min(snap_level, amr_maxlevel)
 x(:, 1) = [third_node(sep*madm(2)/mtot, hsnap), 0._dp, 0._dp]
 x(:, 2) = [third_node(-sep*madm(1)/mtot, hsnap), 0._dp, 0._dp]
 d = x(1, 1) - x(1, 2)
 pt = ptan
 if (pt <= 0._dp) pt = pn_circular_momentum(madm(1), madm(2), d)
 p(:, 1) = [0._dp, pt, 0._dp]
 p(:, 2) = -p(:, 1)
 s = 0._dp
 write(*,'(a,2(1x,f8.5),a,f8.4,a,f10.7)') ' binary: masses', madm, '  separation', d, '  P', pt

end subroutine binary_setup

!----------------------------------------------------------------
!+
!  The point (k +- 1/3) h nearest to x, for a level of spacing h whose
!  nodes lie at integer multiples of h. Halving h maps a fraction 1/3 of
!  a cell to 2/3 and back, so the point stays h/3 from the nodes of every
!  finer level too. Odd in x, so an equal-mass binary stays symmetric
!  about the origin.
!+
!----------------------------------------------------------------
pure real(dp) function third_node(x, h)
 real(dp), intent(in) :: x, h
 real(dp) :: y, c(4)

 y = abs(x)/h
 c = floor(y) + [-1._dp, 1._dp, 2._dp, 4._dp]/3._dp
 third_node = sign(max(c(minloc(abs(c - y), 1)), 1._dp/3._dp)*h, x)

end function third_node

!----------------------------------------------------------------
!+
!  Current positions of the two punctures
!+
!----------------------------------------------------------------
function x_punc() result(xp)
 real(dp) :: xp(3, 2)

 xp(:, 1) = nr_puncture_position(1)
 xp(:, 2) = nr_puncture_position(2)

end function x_punc

!----------------------------------------------------------------
!+
!  Wall-clock time (s) of the last output interval: the evolution and,
!  within it, the right-hand sides, ghost filling, restriction, the
!  per-stage projection and regridding (which includes its own ghost
!  fill), then the diagnostics and the constraint norms within them
!+
!----------------------------------------------------------------
subroutine write_timing(dtimes, tdiag)
 real(dp), intent(in) :: dtimes(ntime_nr), tdiag

 write(*,'(a,f9.2,a,5(1x,f8.2),a,f8.2,a,f8.2,a)') ' wall: evolve', dtimes(1), &
    '  rhs/fill/restrict/post/regrid', dtimes(2:6), '  diag', tdiag, ' (constraints', tcon, ')'

end subroutine write_timing

!----------------------------------------------------------------
!+
!  Header of the time-series file
!+
!----------------------------------------------------------------
subroutine write_ev_header(iu)
 integer, intent(in) :: iu
 integer :: k, c

 write(iu,'(a)', advance='no') '# [01 time] [02 x1] [03 y1] [04 z1] [05 x2] [06 y2] [07 z2] [08 sep] [09 H_L1] [10 M_L1]'
 c = 10
 do k = 1, nrad
    write(iu,'(6(a,i2.2,a,i0,a))', advance='no') &
       ' [', c+1, ' Re(rPsi4_22)_r', nint(rext(k)), ']', ' [', c+2, ' Im(rPsi4_22)_r', nint(rext(k)), ']', &
       ' [', c+3, ' dE/dt_r', nint(rext(k)), ']', ' [', c+4, ' E_r', nint(rext(k)), ']', &
       ' [', c+5, ' dJz/dt_r', nint(rext(k)), ']', ' [', c+6, ' Jz_r', nint(rext(k)), ']'
    c = c + 6
 enddo
 write(iu,'(2(a,i2.2,a))') ' [', c+1, ' H_L2_shell]', ' [', c+2, ' M_L2_shell]'

end subroutine write_ev_header

!----------------------------------------------------------------
!+
!  One line of the time series: punctures, constraints and the waves
!  extracted on each sphere, then the L2 norms of the constraints over
!  the shell mtot < r < 20 mtot about the punctures (r = distance to the
!  nearest one), which excludes the puncture interiors
!+
!----------------------------------------------------------------
subroutine write_ev(iu)
 integer, intent(in) :: iu
 real(dp) :: xp(3, 2), cnorm, hnorm, mnorm, dedt, djdt, hshell, mshell, tw
 complex(dp), allocatable :: psi4(:)
 complex(dp) :: c22
 integer :: k

 xp = x_punc()
 tw = omp_get_wtime()
 call nr_constraints(cnorm, hnorm, mnorm, shell=[1._dp, 20._dp]*mtot, hshell=hshell, mshell=mshell)
 tcon = omp_get_wtime() - tw
 write(iu,'(10(es18.10,1x))', advance='no') t, xp(:, 1), xp(:, 2), norm2(xp(:, 1) - xp(:, 2)), hnorm, mnorm
 do k = 1, nrad
    call sample_psi4(spheres(k), psi4)
    call gw_sphere_update(spheres(k), t, psi4, dedt, djdt)
    c22 = gw_sphere_mode22(spheres(k), psi4)
    write(iu,'(6(es18.10,1x))', advance='no') rext(k)*real(c22), rext(k)*aimag(c22), &
       dedt, spheres(k)%erad, djdt, spheres(k)%jrad
 enddo
 write(iu,'(2(es18.10,1x))') hshell, mshell
 flush(iu)
 write(*,'(a,f10.3,a,f9.4,a,es10.3,a,es10.3,a,i0)') ' t =', t, '  separation =', norm2(xp(:, 1) - xp(:, 2)), &
    '  <|H|> =', hnorm, '  ||H||_shell =', hshell, '  blocks = ', nr_nblocks()

end subroutine write_ev

!----------------------------------------------------------------
!+
!  Psi4 at the points of an extraction sphere
!+
!----------------------------------------------------------------
subroutine sample_psi4(sph, psi4)
 type(gw_sphere), intent(in) :: sph
 complex(dp), allocatable, intent(out) :: psi4(:)
 integer :: ip

 allocate(psi4(sph%npt))
 !$omp parallel do default(shared) private(ip) schedule(dynamic)
 do ip = 1, sph%npt
    psi4(ip) = nr_psi4(sph%x(:, ip))
 enddo
 !$omp end parallel do

end subroutine sample_psi4

!----------------------------------------------------------------
!+
!  Append the ADM mass and angular momentum on each sphere to a file
!+
!----------------------------------------------------------------
subroutine write_adm(filename, label)
 character(len=*), intent(in) :: filename, label
 real(dp), allocatable :: fm(:,:), pk(:,:,:)
 real(dp) :: madm_r, jz_r
 integer :: k, ip, iu

 open(newunit=iu, file=filename, position='append')
 write(iu,'(a,a,a,f12.4)') '# ', label, '  t = ', nr_time()
 do k = 1, nrad
    allocate(fm(3, spheres(k)%npt), pk(3, 3, spheres(k)%npt))
    !$omp parallel do default(shared) private(ip) schedule(dynamic)
    do ip = 1, spheres(k)%npt
       call nr_adm_integrands(spheres(k)%x(:, ip), fm(:, ip), pk(:, :, ip))
    enddo
    !$omp end parallel do
    call gw_sphere_adm(spheres(k), fm, pk, madm_r, jz_r)
    write(iu,'(a,f8.2,a,f12.8,a,f12.8)') ' r = ', rext(k), '  M_ADM = ', madm_r, '  J_z = ', jz_r
    write(*,'(1x,a,a,f8.2,a,f12.8,a,f12.8)') label, ': r = ', rext(k), '  M_ADM = ', madm_r, '  J_z = ', jz_r
    deallocate(fm, pk)
 enddo
 close(iu)

end subroutine write_adm

!----------------------------------------------------------------
!+
!  Write the infile with the current options
!+
!----------------------------------------------------------------
subroutine write_infile(filename)
 character(len=*), intent(in) :: filename
 integer :: iu

 open(newunit=iu, file=filename, status='replace')
 write(iu,"(a)") '# input file for nr'
 write(iu,"(/,a)") '# snapshot to start from'
 call write_inopt(dumpfile, 'dumpfile', 'snapshot to continue from (none = puncture initial data)', iu)
 write(iu,"(/,a)") '# binary'
 call write_inopt(mtot, 'mtot', 'total mass of the punctures', iu)
 call write_inopt(q, 'q', 'mass ratio m2/m1 <= 1', iu)
 call write_inopt(sep, 'sep', 'coordinate separation', iu)
 call write_inopt(ptan, 'ptan', 'tangential momentum of each hole (0 = 2PN quasi-circular)', iu)
 call write_inopt(snap_level, 'snap_level', 'punctures start h/3 from the nodes of this level (h = dxroot/2**level)', iu)
 write(iu,"(/,a)") '# root grid and run'
 call write_inopt(nroot, 'nroot', 'root nodes per dimension (a multiple of amr_blocksize)', iu)
 call write_inopt(dxroot, 'dxroot', 'root grid spacing', iu)
 call write_inopt(tmax, 'tmax', 'end time', iu)
 call write_inopt(dtdump, 'dtdump', 'interval of the snapshots (0 = none)', iu)
 write(iu,"(/,a)") '# wave extraction'
 call write_inopt(nrad, 'nrad', 'number of extraction radii (at most 4)', iu)
 call write_inopt(rext(1), 'rext1', 'extraction radius 1', iu)
 call write_inopt(rext(2), 'rext2', 'extraction radius 2', iu)
 call write_inopt(rext(3), 'rext3', 'extraction radius 3', iu)
 call write_inopt(rext(4), 'rext4', 'extraction radius 4', iu)
 call write_inopt(nth, 'nth', 'points in theta on the spheres', iu)
 call write_inopt(nph, 'nph', 'points in phi on the spheres', iu)
 call write_inopt(tjunk, 'tjunk', 'start integrating Psi4 at t = r + tjunk', iu)
 write(iu,"(/,a)") '# slices of the metric for a host code'
 call write_inopt(dtslice, 'dtslice', 'interval between slices (0 = none)', iu)
 call write_inopt(slices%n, 'nslice', 'nodes per dimension of each box', iu)
 call write_inopt(slices%nbox, 'nslicebox', 'number of nested boxes', iu)
 call write_inopt(slices%wmin, 'wslice', 'half-width of the innermost box (doubling outwards)', iu)
 call nr_write_options(iu)
 close(iu)

end subroutine write_infile

!----------------------------------------------------------------
!+
!  Read the options from the infile, or write it with the defaults if
!  it does not exist
!+
!----------------------------------------------------------------
subroutine read_infile(filename, ierr)
 character(len=*), intent(in) :: filename
 integer, intent(out) :: ierr
 type(inopts), allocatable :: db(:)
 logical :: iexist
 integer :: nerr

 ierr = 0
 ! moving-puncture defaults, also for options missing from an older infile
 call set_puncture_defaults()
 inquire(file=filename, exist=iexist)
 if (.not. iexist) then
    call write_infile(filename)
    write(*,'(a,a,a)') ' wrote ', trim(filename), ' with the default options: edit and rerun'
    ierr = 1
    return
 endif
 nerr = 0
 call open_db_from_file(db, filename, 21, ierr)
 if (ierr /= 0) return
 ! an infile without dumpfile (from before restarts were set in the infile)
 ! starts from puncture initial data
 call read_inopt(dumpfile, 'dumpfile', db, err=ierr, default='none')
 ierr = 0
 call read_inopt(mtot, 'mtot', db, min=0._dp, errcount=nerr)
 call read_inopt(q, 'q', db, min=0._dp, max=1._dp, errcount=nerr)
 call read_inopt(sep, 'sep', db, min=0._dp, errcount=nerr)
 call read_inopt(ptan, 'ptan', db, errcount=nerr)
 call read_inopt(snap_level, 'snap_level', db, min=0, default=snap_level, errcount=nerr)
 call read_inopt(nroot, 'nroot', db, min=8, errcount=nerr)
 call read_inopt(dxroot, 'dxroot', db, min=0._dp, errcount=nerr)
 call read_inopt(tmax, 'tmax', db, errcount=nerr)
 call read_inopt(dtdump, 'dtdump', db, min=0._dp, default=dtdump, errcount=nerr)
 call read_inopt(nrad, 'nrad', db, min=0, max=maxrad, errcount=nerr)
 call read_inopt(rext(1), 'rext1', db, errcount=nerr)
 call read_inopt(rext(2), 'rext2', db, errcount=nerr)
 call read_inopt(rext(3), 'rext3', db, errcount=nerr)
 call read_inopt(rext(4), 'rext4', db, errcount=nerr)
 call read_inopt(nth, 'nth', db, min=2, errcount=nerr)
 call read_inopt(nph, 'nph', db, min=4, errcount=nerr)
 call read_inopt(tjunk, 'tjunk', db, errcount=nerr)
 call read_inopt(dtslice, 'dtslice', db, min=0._dp, default=0._dp, errcount=nerr)
 call read_inopt(slices%n, 'nslice', db, min=4, default=slices%n, errcount=nerr)
 call read_inopt(slices%nbox, 'nslicebox', db, min=1, default=slices%nbox, errcount=nerr)
 call read_inopt(slices%wmin, 'wslice', db, min=0._dp, default=slices%wmin, errcount=nerr)
 call nr_read_options(db, nerr)
 call close_db(db)
 if (nerr > 0) then
    write(*,'(a,i0,a)') ' ERROR: ', nerr, ' errors reading the infile'
    ierr = 2
 endif
 if (mod(nroot, amr_blocksize) /= 0) then
    write(*,'(a)') ' ERROR: nroot must be a multiple of amr_blocksize'
    ierr = 3
 endif

end subroutine read_infile

!----------------------------------------------------------------
!+
!  Defaults of the NR options for moving punctures: Z4c with the
!  1+log lapse and the Gamma-driver shift, upwinded advection, a
!  radiative outer boundary, the algebraic constraints det(gt) = 1 and
!  tr(At) = 0 enforced after every stage, and 6 levels of refinement
!  (M/16 for M = 1)
!+
!----------------------------------------------------------------
subroutine set_puncture_defaults()
 use nr_options, only: evolve_formulation, shift_gauge, upwind_advection, chi_floor, outer_bc, &
      bssn_eta, wave_radius, wave_level, eps_diss, punc_radius, amr_blocksize, enforce_algebraic, &
      kappa1, kappa2

 ! Z4c with constraint damping keeps the orbit at finest spacing M/16,
 ! where BSSN needs M/32
 evolve_formulation = 'z4c'
 kappa1 = 0.02_dp
 kappa2 = 0._dp
 shift_gauge = 'puncture'
 bssn_eta = 1._dp
 upwind_advection = .true.
 chi_floor = 1.e-4_dp
 enforce_algebraic = .true.
 eps_diss = 0.2_dp
 outer_bc = 'radiative'
 amr_maxlevel = 6
 amr_blocksize = 8
 punc_radius = 1._dp
 wave_radius = 80._dp
 wave_level = 1

end subroutine set_puncture_defaults

end program nr
