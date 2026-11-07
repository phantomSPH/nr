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
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: those of nr_options
!
! :Dependencies: kinds, mesh_cartesian, nr_evolve, nr_options, matter_source,
!                integrators, spacetime_grid, infile_utils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: evolve_nvars, evolve_rhs, evolve_constraints, evolve_from_adm, &
      evolve_export_spacetime_grid, evolve_apply_options, get_formulation_name, evolve_max_expansion
 use nr_options, only: write_options_evolve, read_options_evolve, courant, courant_expansion, fd_order, &
      lapse_gauge_id, lapse_id_1pluslog
 use matter_source, only: set_tmunu_source, clear_tmunu_source, tmunu_func
 use integrators, only: rk4_step_mesh
 use spacetime_grid, only: spacetime_grid_type
 use infile_utils, only: inopts
 implicit none

 !--real kind of all arrays passed through this interface
 integer, parameter, public :: nr_dp = dp

 !--routine of the host returning T_munu on the grid nodes for a given metric
 public :: tmunu_func
 public :: nr_linked, nr_init, nr_evolve_to, nr_get_metric, nr_time, nr_constraints
 public :: nr_formulation, nr_finalise, nr_dt_expansion, nr_solve_constraints
 public :: nr_write_options, nr_read_options

 private

 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:), tmunu(:,:,:,:,:)
 type(spacetime_grid_type) :: grid, stage_grid
 real(dp) :: t_nr = 0._dp
 procedure(tmunu_func), pointer :: host_tmunu => null()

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

 call evolve_apply_options(ierr)
 if (ierr /= 0) return
 call nr_finalise()
 call mesh_cartesian_init(mesh, nx=n(1), ny=n(2), nz=n(3), nghost=3, nvar=evolve_nvars(), &
      dx=dx(1), dy=dx(2), dz=dx(3), x0=origin(1), y0=origin(2), z0=origin(3))
 call mesh%allocate_fields()
 allocate(u, u_new, mold=mesh%u)
 allocate(tmunu(0:3, 0:3, n(1), n(2), n(3)))
 u = 0._dp
 host_tmunu => get_tmunu
 t_nr = t0
 call evolve_from_adm(mesh, t_nr, alpha, beta, g3, u, kij)
 call evolve_export_spacetime_grid(mesh, t_nr, u, grid)

end subroutine nr_init

!----------------------------------------------------------------
!+
!  Evolve from the current time to t_end in RK4 steps limited by the
!  Courant condition and, if courant_expansion > 0, by the volume
!  expansion rate, |alpha K| dt < courant_expansion
!+
!----------------------------------------------------------------
subroutine nr_evolve_to(t_end, nsteps)
 real(dp), intent(in) :: t_end
 integer, intent(out), optional :: nsteps
 real(dp) :: dt, rate
 integer :: istep

 istep = 0
 do while (t_nr < t_end)
    dt = courant * minval(mesh_spacing()) / char_speed(grid)
    if (courant_expansion > 0._dp) then
       rate = evolve_max_expansion(mesh, u)
       if (rate > 0._dp) dt = min(dt, courant_expansion / rate)
    endif
    dt = min(dt, t_end - t_nr)
    call rk4_step_mesh(mesh, t_nr, dt, u, api_rhs, u_new)
    u = u_new
    mesh%u = u
    t_nr = t_nr + dt
    istep = istep + 1
    call evolve_export_spacetime_grid(mesh, t_nr, u, grid)
 enddo
 if (present(nsteps)) nsteps = istep

end subroutine nr_evolve_to

!----------------------------------------------------------------
!+
!  RHS with the matter source returned by the host for the metric
!  of the current Runge-Kutta stage
!+
!----------------------------------------------------------------
subroutine api_rhs(mesh_in, t, ustage, dudt)
 class(mesh_type), intent(inout) :: mesh_in
 real(dp), intent(in) :: t
 real(dp), intent(in) :: ustage(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)

 call evolve_export_spacetime_grid(mesh_in, t, ustage, stage_grid)
 call host_tmunu(t, stage_grid%gcov, stage_grid%metricderivs, tmunu)
 call set_tmunu_source(tmunu)
 call evolve_rhs(mesh_in, t, ustage, dudt)

end subroutine api_rhs

!----------------------------------------------------------------
!+
!  Timestep limit courant_expansion/max(|alpha K|, host_rate) from the
!  expansion rate and, optionally, a rate of change of the matter given by
!  the host (huge if courant_expansion = 0), for the host's own time
!  integration
!+
!----------------------------------------------------------------
real(dp) function nr_dt_expansion(host_rate)
 real(dp), intent(in), optional :: host_rate
 real(dp) :: rate

 nr_dt_expansion = huge(1._dp)
 if (courant_expansion > 0._dp) then
    rate = evolve_max_expansion(mesh, u)
    if (present(host_rate)) rate = max(rate, host_rate)
    if (rate > 0._dp) nr_dt_expansion = courant_expansion / rate
 endif

end function nr_dt_expansion

!----------------------------------------------------------------
!+
!  Grid spacing in each direction
!+
!----------------------------------------------------------------
function mesh_spacing() result(dx)
 real(dp) :: dx(3)

 dx = [mesh%dx, mesh%dy, mesh%dz]

end function mesh_spacing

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
!  Metric and its spatial derivatives at the grid nodes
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

 nr_time = t_nr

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
!  L2 norm of the constraints, with the matter source returned by the
!  host for the current metric, and optionally the L1 norms (mean absolute
!  value) of the Hamiltonian constraint and of the magnitude of the
!  momentum constraint
!+
!----------------------------------------------------------------
subroutine nr_constraints(cnorm, hnorm, mnorm)
 real(dp), intent(out) :: cnorm
 real(dp), intent(out), optional :: hnorm, mnorm

 call host_tmunu(t_nr, grid%gcov, grid%metricderivs, tmunu)
 call set_tmunu_source(tmunu)
 call evolve_constraints(mesh, t_nr, u, cnorm, hnorm=hnorm, mnorm=mnorm)

end subroutine nr_constraints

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

 if (allocated(u)) deallocate(u)
 if (allocated(u_new)) deallocate(u_new)
 if (allocated(tmunu)) deallocate(tmunu)
 call mesh_cartesian_destroy(mesh)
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
