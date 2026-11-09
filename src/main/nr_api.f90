!--------------------------------------------------------------------------!
! NR code — public interface for a host code (e.g. Phantom)
!--------------------------------------------------------------------------!
module nr_api
!
! The interface through which a host code drives the NR evolution of the
! metric on a periodic, vertex-centred Cartesian grid: node (i,j,k) is at
! origin + (i-1,j-1,k-1)*dx for i = 1..n, and node n+1 is node 1. This is
! the layout of Phantom's metric_et_utils grid.
!
! The host supplies the initial ADM data and a routine that returns the
! covariant stress-energy tensor T_munu at the grid nodes for a given
! 4-metric on the grid. nr_evolve_to calls it at every Runge-Kutta stage, so
! the matter source is consistent with the metric at each stage.
!
! All grid arrays have the shapes of spacetime_grid: gcov(0:3,0:3,nx,ny,nz)
! and metricderivs(0:3,0:3,3,nx,ny,nz) (spatial derivatives d_i g_munu).
!
! With amr_maxlevel > 0 the grid is the root of a hierarchy of refined
! blocks (amr_hierarchy) of nb^3 nodes, created by nr_regrid from the
! refinement criteria of amr_tagging and from points given by the host
! (e.g. particles whose smoothing lengths need a finer grid). The matter
! on the blocks must then be dust, set block by block with
! nr_set_dust_source; the host reads the metric of each block with
! nr_get_block_metric, on (nb+2)^3 nodes from one node below the block's
! first node to one node beyond its last, so that every point of the
! block's region can be interpolated from it.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: those of nr_options
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, amr_hierarchy, amr_tagging, nr_evolve,
!                nr_options, conformal_layout, matter_source, spacetime_grid, infile_utils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_outgoing
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init
 use amr_hierarchy, only: amr_grid, amr_block, amr_init, amr_destroy, amr_advance, amr_regrid, &
      amr_covered, amr_find
 use amr_tagging, only: amr_tag_default, amr_clear_tags, tag_curv_tol, ntag_vars, tag_vars, amr_set_sphere
 use nr_evolve, only: evolve_nvars, evolve_rhs, evolve_constraints, evolve_from_adm, &
      evolve_export_spacetime_grid, evolve_apply_options, get_formulation_name, evolve_max_expansion, &
      iformulation, iform_ghg
 use nr_options, only: write_options_evolve, read_options_evolve, courant, courant_expansion, fd_order, &
      lapse_gauge_id, lapse_id_1pluslog, amr_maxlevel, amr_blocksize, amr_curv_tol
 use conformal_layout, only: ivar_chi, ivar_alpha
 use matter_source, only: set_tmunu_source, clear_tmunu_source, tmunu_func, dust_tmunu
 use spacetime_grid, only: spacetime_grid_type
 use infile_utils, only: inopts
 implicit none

 !--real kind of all arrays passed through this interface
 integer, parameter, public :: nr_dp = dp

 !--routine of the host returning T_munu on the grid nodes for a given metric
 public :: tmunu_func
 public :: nr_linked, nr_init, nr_evolve_to, nr_get_metric, nr_time, nr_constraints
 public :: nr_formulation, nr_finalise, nr_dt_expansion, nr_solve_constraints
 public :: nr_set_dust_source
 public :: nr_regrid, nr_nblocks, nr_blocksize, nr_get_block, nr_get_block_metric, nr_set_refine_sphere
 public :: nr_maxlevel, nr_find_block
 public :: nr_write_options, nr_read_options

 private

 !--coordinate densities of dust on one block at the two times of tdust
 type :: dust_t
  real(dp), allocatable :: d(:,:,:,:), p(:,:,:,:,:)
 end type dust_t

 type(amr_grid) :: hier
 real(dp), allocatable :: tmunu(:,:,:,:,:)
 type(spacetime_grid_type) :: grid
 procedure(tmunu_func), pointer :: host_tmunu => null()
 ! dust source: coordinate densities D and D u_i at times t0 and t1 on each
 ! block (0 = the root grid), between which the evolution interpolates
 ! linearly (instead of calling the host)
 logical :: use_dust = .false.
 real(dp) :: tdust(2) = 0._dp
 type(dust_t), allocatable :: dust(:)

contains

!----------------------------------------------------------------
!+
!  The NR library is linked (a stub of this module returns .false.)
!+
!----------------------------------------------------------------
logical function nr_linked()

 nr_linked = .true.

end function nr_linked

!----------------------------------------------------------------
!+
!  Set up the grid and the initial data from ADM variables at the
!  nodes: lapse alpha(nx,ny,nz), shift beta(3,nx,ny,nz), spatial metric
!  g3(3,3,nx,ny,nz) and extrinsic curvature kij(3,3,nx,ny,nz)
!+
!----------------------------------------------------------------
subroutine nr_init(n, origin, dx, t0, alpha, beta, g3, kij, get_tmunu, ierr)
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: origin(3), dx(3), t0
 real(dp), intent(in) :: alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:)
 procedure(tmunu_func) :: get_tmunu
 integer, intent(out) :: ierr
 real(dp), allocatable :: u(:,:,:,:)

 call evolve_apply_options(ierr)
 if (ierr /= 0) return
 call nr_finalise()
 call amr_init(hier, n, dx, origin, [bc_periodic, bc_periodic, bc_periodic], evolve_nvars(), &
      amr_blocksize, amr_maxlevel, 2, ierr)
 if (ierr /= 0) return
 hier%t = t0
 allocate(u, source=hier%blk(0)%u)
 call evolve_from_adm(hier%blk(0), t0, alpha, beta, g3, u, kij)
 hier%blk(0)%u = u
 call hier%blk(0)%fill_ghosts()
 allocate(tmunu(0:3, 0:3, n(1), n(2), n(3)))
 allocate(dust(0:0))
 host_tmunu => get_tmunu
 call set_refinement_criteria()
 call evolve_export_spacetime_grid(hier%blk(0), t0, hier%blk(0)%u, grid)

end subroutine nr_init

!----------------------------------------------------------------
!+
!  Curvature criterion from the options: relative second differences of
!  chi and alpha for the conformal formulations
!+
!----------------------------------------------------------------
subroutine set_refinement_criteria()

 call amr_clear_tags()
 tag_curv_tol = amr_curv_tol
 if (iformulation /= iform_ghg) then
    ntag_vars = 2
    tag_vars(1:2) = [ivar_chi, ivar_alpha]
 endif

end subroutine set_refinement_criteria

!----------------------------------------------------------------
!+
!  Set refinement sphere i (centre x, radius r) down to the given level,
!  e.g. following a black hole (applied at the next nr_regrid)
!+
!----------------------------------------------------------------
subroutine nr_set_refine_sphere(i, x, r, level)
 integer, intent(in) :: i, level
 real(dp), intent(in) :: x(3), r

 call amr_set_sphere(i, x, r, level)

end subroutine nr_set_refine_sphere

!----------------------------------------------------------------
!+
!  Rebuild the refined blocks from the refinement criteria and, if given,
!  points xpt(3,npt) of radius rpt that need refinement down to level lpt.
!  The dust source must be set again for the new blocks afterwards
!+
!----------------------------------------------------------------
subroutine nr_regrid(changed, xpt, rpt, lpt)
 logical, intent(out) :: changed
 real(dp), intent(in), optional :: xpt(:,:), rpt(:)
 integer, intent(in), optional :: lpt(:)

 changed = .false.
 if (hier%maxlevel <= 0) return
 call amr_regrid(hier, amr_tag_default, changed, xpt, rpt, lpt)
 if (changed) then
    if (allocated(dust)) deallocate(dust)
    allocate(dust(0:hier%nblk))
 endif

end subroutine nr_regrid

!----------------------------------------------------------------
!+
!  Number of refined blocks, and nodes per block and dimension
!+
!----------------------------------------------------------------
integer function nr_nblocks()

 nr_nblocks = hier%nblk

end function nr_nblocks

integer function nr_blocksize()

 nr_blocksize = hier%nb

end function nr_blocksize

!----------------------------------------------------------------
!+
!  Deepest level of refinement allowed (0 = uniform grid)
!+
!----------------------------------------------------------------
integer function nr_maxlevel()

 nr_maxlevel = hier%maxlevel

end function nr_maxlevel

!----------------------------------------------------------------
!+
!  Refined block at level >= 1 with block coordinates c (the block at
!  c covers the nodes c nb .. c nb + nb - 1 of its level, counted from
!  the origin of the root grid; wrapped on periodic grids), or -1
!+
!----------------------------------------------------------------
integer function nr_find_block(level, c)
 integer, intent(in) :: level, c(3)

 nr_find_block = -1
 if (level >= 1 .and. level < hier%nlev) nr_find_block = amr_find(hier, level, c)

end function nr_find_block

!----------------------------------------------------------------
!+
!  Refined block id (1..nr_nblocks): its level, the position of its first
!  node, its grid spacing, its parent (0 = root grid) and its children
!  (-1 = none) in the octants (x,y,z) -> 1 + ix + 2 iy + 4 iz
!+
!----------------------------------------------------------------
subroutine nr_get_block(id, level, origin, dx, parent, child)
 integer, intent(in) :: id
 integer, intent(out) :: level, parent, child(8)
 real(dp), intent(out) :: origin(3), dx(3)

 associate(b => hier%blk(id))
    level = b%level
    origin = [b%x0, b%y0, b%z0]
    dx = [b%dx, b%dy, b%dz]
    parent = b%parent
    child = b%child
 end associate

end subroutine nr_get_block

!----------------------------------------------------------------
!+
!  Metric and its spatial derivatives on the (nb+2)^3 nodes of block id
!  from one node below its first node to one beyond its last. The
!  derivatives are centred differences using the block's ghost cells
!+
!----------------------------------------------------------------
subroutine nr_get_block_metric(id, gcov, gcon, sqrtg, metricderivs)
 integer, intent(in) :: id
 real(dp), intent(out) :: gcov(0:, 0:, :, :, :), gcon(0:, 0:, :, :, :), sqrtg(:,:,:)
 real(dp), intent(out) :: metricderivs(0:, 0:, :, :, :, :)
 type(cartesian_mesh) :: ext
 type(spacetime_grid_type), allocatable :: full
 real(dp), allocatable :: u(:,:,:,:)
 integer :: ng, m, lo, hi

 associate(b => hier%blk(id))
    ! the block with its ghost cells as the interior of a non-periodic mesh
    ng = b%nghost
    m = b%nx + 2*ng
    call mesh_cartesian_init(ext, nx=m, ny=m, nz=m, nghost=0, nvar=b%nvar, dx=b%dx, dy=b%dy, dz=b%dz, &
         x0=b%x0 - ng*b%dx, y0=b%y0 - ng*b%dy, z0=b%z0 - ng*b%dz, &
         bc_x=bc_outgoing, bc_y=bc_outgoing, bc_z=bc_outgoing)
    allocate(u(m, m, m, b%nvar))
    u = b%u
    allocate(full)
    call evolve_export_spacetime_grid(ext, hier%t(b%level), u, full)
    lo = ng
    hi = ng + b%nx + 1
 end associate
 gcov = full%gcov(:, :, lo:hi, lo:hi, lo:hi)
 gcon = full%gcon(:, :, lo:hi, lo:hi, lo:hi)
 sqrtg = full%sqrtg(lo:hi, lo:hi, lo:hi)
 metricderivs = full%metricderivs(:, :, :, lo:hi, lo:hi, lo:hi)

end subroutine nr_get_block_metric

!----------------------------------------------------------------
!+
!  Evolve from the current time to t_end in steps of the root grid
!  limited by the Courant condition and, if courant_expansion > 0, by the
!  volume expansion rate, |alpha K| dt < courant_expansion, on every level
!+
!----------------------------------------------------------------
subroutine nr_evolve_to(t_end, nsteps)
 real(dp), intent(in) :: t_end
 integer, intent(out), optional :: nsteps
 real(dp) :: dt
 integer :: istep

 istep = 0
 do while (nr_time() < t_end)
    dt = courant * minval(hier%dx0) / char_speed(grid)
    dt = min(dt, nr_dt_expansion(), t_end - nr_time())
    call amr_advance(hier, dt, api_rhs)
    istep = istep + 1
    call evolve_export_spacetime_grid(hier%blk(0), nr_time(), hier%blk(0)%u, grid)
 enddo
 if (present(nsteps)) nsteps = istep

end subroutine nr_evolve_to

!----------------------------------------------------------------
!+
!  RHS with the matter source for the metric of the current Runge-Kutta
!  stage, on the root grid or on a refined block
!+
!----------------------------------------------------------------
subroutine api_rhs(mesh_in, t, ustage, dudt)
 class(mesh_type), intent(inout) :: mesh_in
 real(dp), intent(in) :: t
 real(dp), intent(in) :: ustage(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)
 type(spacetime_grid_type), allocatable :: stage_grid
 real(dp), allocatable :: tm(:,:,:,:,:)
 real(dp) :: f
 integer :: id

 id = 0
 select type (mesh_in)
 class is (amr_block)
    id = mesh_in%id
 end select
 allocate(stage_grid)
 call evolve_export_spacetime_grid(mesh_in, t, ustage, stage_grid)
 allocate(tm(0:3, 0:3, mesh_in%nx, mesh_in%ny, mesh_in%nz))
 if (use_dust) then
    ! dust T_munu from the coordinate densities at t (linear in time) in the
    ! metric of this stage
    f = 0._dp
    if (tdust(2) > tdust(1)) f = (t - tdust(1)) / (tdust(2) - tdust(1))
    associate(dd => dust(id))
       call dust_tmunu(stage_grid%gcov, (1._dp - f)*dd%d(:,:,:,1) + f*dd%d(:,:,:,2), &
                       (1._dp - f)*dd%p(:,:,:,:,1) + f*dd%p(:,:,:,:,2), tm)
    end associate
 elseif (id == 0) then
    call host_tmunu(t, stage_grid%gcov, stage_grid%metricderivs, tm)
 else
    write(*,'(a)') ' ERROR: nr_api: refined blocks need the dust source (nr_set_dust_source)'
    stop 1
 endif
 call set_tmunu_source(tm)
 call evolve_rhs(mesh_in, t, ustage, dudt)

end subroutine api_rhs

!----------------------------------------------------------------
!+
!  Set the matter source for the next evolution as dust, given its
!  coordinate densities dens = sqrt(gamma) rho W and mom = dens u_i on the
!  grid at times t0 and t1: the evolution interpolates them linearly in
!  time and computes T_munu in the metric of each Runge-Kutta stage, so
!  that the host is not called at every stage. id is the refined block
!  (on its nb^3 nodes), or the root grid if absent or 0. With refined
!  blocks, every block must be set
!+
!----------------------------------------------------------------
subroutine nr_set_dust_source(t0, dens0, mom0, t1, dens1, mom1, id)
 real(dp), intent(in) :: t0, t1, dens0(:,:,:), mom0(:,:,:,:), dens1(:,:,:), mom1(:,:,:,:)
 integer, intent(in), optional :: id
 integer :: n(3), ib

 ib = 0
 if (present(id)) ib = id
 n = shape(dens0)
 associate(dd => dust(ib))
    if (allocated(dd%d)) then
       if (any(shape(dd%d(:,:,:,1)) /= n)) deallocate(dd%d, dd%p)
    endif
    if (.not. allocated(dd%d)) allocate(dd%d(n(1), n(2), n(3), 2), dd%p(3, n(1), n(2), n(3), 2))
    dd%d(:,:,:,1) = dens0
    dd%d(:,:,:,2) = dens1
    dd%p(:,:,:,:,1) = mom0
    dd%p(:,:,:,:,2) = mom1
 end associate
 tdust = [t0, t1]
 use_dust = .true.

end subroutine nr_set_dust_source

!----------------------------------------------------------------
!+
!  Timestep limit courant_expansion/max(|alpha K|, host_rate) from the
!  expansion rate and, optionally, a rate of change of the matter given by
!  the host (huge if courant_expansion = 0), for the host's own time
!  integration. Level l steps with dt/2^l, so its rate counts 2^-l
!+
!----------------------------------------------------------------
real(dp) function nr_dt_expansion(host_rate)
 real(dp), intent(in), optional :: host_rate
 real(dp) :: rate
 integer :: id

 nr_dt_expansion = huge(1._dp)
 if (courant_expansion > 0._dp) then
    rate = 0._dp
    do id = 0, hier%nblk
       rate = max(rate, evolve_max_expansion(hier%blk(id), hier%blk(id)%u) / 2._dp**hier%blk(id)%level)
    enddo
    if (present(host_rate)) rate = max(rate, host_rate)
    if (rate > 0._dp) nr_dt_expansion = courant_expansion / rate
 endif

end function nr_dt_expansion

!----------------------------------------------------------------
!+
!  Largest coordinate speed of the characteristics on the grid:
!  light speed alpha sqrt(gamma^ii) + |beta^i|, times sqrt(2) for the
!  1+log slicing, whose gauge speed is sqrt(2) times the speed of light
!+
!----------------------------------------------------------------
real(dp) function char_speed(g)
 type(spacetime_grid_type), intent(in) :: g
 real(dp) :: alpha, beta, gamma_ii, vmax
 integer :: i, j, k, d

 vmax = 0._dp
 !$omp parallel do default(shared) collapse(2) private(i, j, k, d, alpha, beta, gamma_ii) &
 !$omp reduction(max:vmax)
 do k = 1, g%nz
    do j = 1, g%ny
       do i = 1, g%nx
          ! g^00 = -1/alpha^2, g^0i = beta^i/alpha^2, g^ij = gamma^ij - beta^i beta^j/alpha^2
          alpha = 1._dp / sqrt(-g%gcon(0, 0, i, j, k))
          do d = 1, 3
             beta = g%gcon(0, d, i, j, k) * alpha**2
             gamma_ii = g%gcon(d, d, i, j, k) + beta**2 / alpha**2
             vmax = max(vmax, alpha * sqrt(gamma_ii) + abs(beta))
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 char_speed = vmax
 if (lapse_gauge_id() == lapse_id_1pluslog) char_speed = sqrt(2._dp) * char_speed

end function char_speed

!----------------------------------------------------------------
!+
!  Metric and its spatial derivatives at the nodes of the root grid
!+
!----------------------------------------------------------------
subroutine nr_get_metric(gcov, gcon, sqrtg, metricderivs)
 real(dp), intent(out) :: gcov(0:, 0:, :, :, :), gcon(0:, 0:, :, :, :), sqrtg(:,:,:)
 real(dp), intent(out) :: metricderivs(0:, 0:, :, :, :, :)

 gcov = grid%gcov
 gcon = grid%gcon
 sqrtg = grid%sqrtg
 metricderivs = grid%metricderivs

end subroutine nr_get_metric

!----------------------------------------------------------------
!+
!  Current time of the NR evolution
!+
!----------------------------------------------------------------
real(dp) function nr_time()

 nr_time = hier%t(0)

end function nr_time

!----------------------------------------------------------------
!+
!  Initial lapse, 3-metric g3 and extrinsic curvature kij on the periodic
!  grid that satisfy the discrete Hamiltonian and momentum constraints for
!  dust with coordinate densities dens = sqrt(gamma) rho W and mom = dens u_i
!  (conformally flat, with uniform alpha K = kmean on the slice of the
!  longitudinal gauge; see constraint_solver). If get_tmunu is given, the
!  matter source at each iteration is the host's T_munu at time t for the
!  trial metric. Returns the number of iterations and the final relative
!  residuals
!+
!----------------------------------------------------------------
subroutine nr_solve_constraints(n, origin, dx, dens, mom, alpha, g3, kij, kmean, niter, hrel, mrel, ierr, &
                                t, get_tmunu)
 use constraint_solver, only: solve_constraints, islice_long
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: origin(3), dx(3), dens(:,:,:), mom(:,:,:,:)
 real(dp), intent(out) :: alpha(:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), kmean, hrel, mrel
 integer, intent(out) :: niter, ierr
 real(dp), intent(in), optional :: t
 procedure(tmunu_func), optional :: get_tmunu

 call solve_constraints(n, dx, origin, fd_order, islice_long, dens, mom, 1.e-12_dp, 50, &
      alpha, g3, kij, kmean, niter, hrel, mrel, ierr, t, get_tmunu)

end subroutine nr_solve_constraints

!----------------------------------------------------------------
!+
!  L2 norm of the constraints and optionally the L1 norms (mean absolute
!  value) of the Hamiltonian constraint and of the magnitude of the
!  momentum constraint. On the root grid alone the matter source is the
!  host's T_munu for the current metric; with refined blocks it is the
!  dust source, and the norms are volume averages over the nodes of each
!  level not covered by a finer level. Optionally returns the constraints
!  at the nodes of the root grid, fields(1:ncon,i,j,k) with H first and
!  M_i next (conformal formulations, root grid only; untouched otherwise)
!+
!----------------------------------------------------------------
subroutine nr_constraints(cnorm, hnorm, mnorm, fields)
 real(dp), intent(out) :: cnorm
 real(dp), intent(out), optional :: hnorm, mnorm
 real(dp), intent(inout), optional :: fields(:,:,:,:)
 real(dp) :: sums(4)
 integer :: id

 if (hier%nblk == 0 .or. .not. use_dust) then
    call host_tmunu(nr_time(), grid%gcov, grid%metricderivs, tmunu)
    call set_tmunu_source(tmunu)
    if (present(fields) .and. iformulation /= iform_ghg) then
       call evolve_constraints(hier%blk(0), nr_time(), hier%blk(0)%u, cnorm, hnorm=hnorm, mnorm=mnorm, &
                               fields=fields)
    else
       call evolve_constraints(hier%blk(0), nr_time(), hier%blk(0)%u, cnorm, hnorm=hnorm, mnorm=mnorm)
    endif
    return
 endif
 ! sums of volume, |H| dV, |M| dV and C^2 dV
 sums = 0._dp
 do id = 0, hier%nblk
    call add_block_constraints(hier%blk(id), sums)
 enddo
 cnorm = sqrt(sums(4) / sums(1))
 if (present(hnorm)) hnorm = sums(2) / sums(1)
 if (present(mnorm)) mnorm = sums(3) / sums(1)

end subroutine nr_constraints

!----------------------------------------------------------------
!+
!  Add the volume, |H| dV, |M| dV and the sum of the squared constraints
!  dV over the nodes of a block not covered by a finer level, with the
!  dust source at the end of the step
!+
!----------------------------------------------------------------
subroutine add_block_constraints(b, sums)
 type(amr_block), intent(inout) :: b
 real(dp), intent(inout) :: sums(4)
 type(spacetime_grid_type), allocatable :: g
 real(dp), allocatable :: u(:,:,:,:), fields(:,:,:,:), tm(:,:,:,:,:)
 logical, allocatable :: mask(:,:,:)
 real(dp) :: cnorm, dvol
 integer :: i, j, k

 allocate(u, source=b%u)
 allocate(g)
 call evolve_export_spacetime_grid(b, hier%t(b%level), u, g)
 allocate(tm(0:3, 0:3, b%nx, b%ny, b%nz), fields(16, b%nx, b%ny, b%nz), mask(b%nx, b%ny, b%nz))
 call dust_tmunu(g%gcov, dust(b%id)%d(:,:,:,2), dust(b%id)%p(:,:,:,:,2), tm)
 call set_tmunu_source(tm)
 fields = 0._dp
 call evolve_constraints(b, hier%t(b%level), u, cnorm, fields=fields)
 call amr_covered(hier, b%id, mask)
 dvol = b%dx * b%dy * b%dz
 do k = 1, b%nz
    do j = 1, b%ny
       do i = 1, b%nx
          if (.not. mask(i, j, k)) cycle
          sums(1) = sums(1) + dvol
          sums(2) = sums(2) + dvol * abs(fields(1, i, j, k))
          sums(3) = sums(3) + dvol * sqrt(sum(fields(2:4, i, j, k)**2))
          sums(4) = sums(4) + dvol * sum(fields(:, i, j, k)**2)
       enddo
    enddo
 enddo

end subroutine add_block_constraints

!----------------------------------------------------------------
!+
!  Name of the formulation in use
!+
!----------------------------------------------------------------
function nr_formulation() result(name)
 character(len=32) :: name

 name = get_formulation_name()

end function nr_formulation

!----------------------------------------------------------------
!+
!  Release the grid and the matter source
!+
!----------------------------------------------------------------
subroutine nr_finalise()

 if (allocated(tmunu)) deallocate(tmunu)
 if (allocated(dust)) deallocate(dust)
 use_dust = .false.
 call amr_destroy(hier)
 call clear_tmunu_source()
 host_tmunu => null()

end subroutine nr_finalise

!----------------------------------------------------------------
!+
!  Write and read the NR options in the host's input file
!+
!----------------------------------------------------------------
subroutine nr_write_options(iunit)
 integer, intent(in) :: iunit

 call write_options_evolve(iunit)

end subroutine nr_write_options

subroutine nr_read_options(db, nerr)
 type(inopts), intent(inout) :: db(:)
 integer, intent(inout) :: nerr

 call read_options_evolve(db, nerr)

end subroutine nr_read_options

end module nr_api
