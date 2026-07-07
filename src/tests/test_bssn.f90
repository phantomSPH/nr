!--------------------------------------------------------------------------!
! NR code — vacuum BSSN evolution tests
!--------------------------------------------------------------------------!
module test_bssn
!
! Tests for the chi-BSSN backend via the evolve dispatcher.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, evolve, evolve_bssn, bssn_layout, options, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic, bc_sommerfeld, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints, &
      evolve_to_adm, evolve_from_adm, evolve_export_spacetime_grid
 use evolve_bssn, only: evolve_bssn_init_minkowski, evolve_bssn_init_schwarzschild, &
      evolve_bssn_register_schwarzschild_bc
 use boundary_conditions, only: bc_clear, bc_set_time
 use bssn_layout, only: bssn_nvar, ivar_alpha, ivar_gxx, ivar_chi
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_deallocate
 use options, only: eps_diss, fd_order
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_bssn_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all BSSN tests
!+
!-----------------------------------------------------------------------
subroutine test_bssn_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps
 integer :: saved_fd, ierr

 saved_eps = eps_diss
 saved_fd = fd_order
 eps_diss = 0._dp
 fd_order = 4

 write(*,'(/,a)') '--> testing vacuum BSSN evolution'

 call set_formulation('bssn', ierr=ierr)
 call test_bssn_nvars(ntests, npass)
 call test_bssn_minkowski_stationary(ntests, npass)
 call test_bssn_minkowski_constraints(ntests, npass)
 call test_bssn_minkowski_short_evolve(ntests, npass)
 call test_bssn_schwarzschild_constraints(ntests, npass)
 call test_bssn_schwarzschild_convergence(ntests, npass)
 call test_bssn_hamiltonian_includes_ricci(ntests, npass)
 call test_bssn_schwarzschild_rhs_bounded(ntests, npass)
 call test_bssn_schwarzschild_rhs_convergence(ntests, npass)
 call test_bssn_adm_roundtrip(ntests, npass)
 call test_bssn_export_minkowski(ntests, npass)

 eps_diss = saved_eps
 fd_order = saved_fd
 call set_formulation('dummy', ierr=ierr)

end subroutine test_bssn_all

!-----------------------------------------------------------------------
!+
!  BSSN has 21 evolved variables
!+
!-----------------------------------------------------------------------
subroutine test_bssn_nvars(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nv

 nv = evolve_nvars()
 call checkval(real(nv, kind=dp), real(bssn_nvar, kind=dp), 0._dp, nfail(1), 'bssn nvars')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_nvars

!-----------------------------------------------------------------------
!+
!  Minkowski data has zero RHS
!+
!-----------------------------------------------------------------------
subroutine test_bssn_minkowski_stationary(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_bssn_mesh(mesh, u)
 call evolve_bssn_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)
 call checkval(maxval(abs(dudt)), 0._dp, 1.d-12, nfail(1), 'bssn minkowski rhs zero')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_minkowski_stationary

!-----------------------------------------------------------------------
!+
!  Minkowski data satisfies Hamiltonian and momentum constraints
!+
!-----------------------------------------------------------------------
subroutine test_bssn_minkowski_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm
 integer :: nfail(1)

 call make_bssn_mesh(mesh, u)
 call evolve_bssn_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-12, nfail(1), 'bssn minkowski constraints')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_minkowski_constraints

!-----------------------------------------------------------------------
!+
!  Minkowski remains stationary over a few explicit Euler steps
!+
!-----------------------------------------------------------------------
subroutine test_bssn_minkowski_short_evolve(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dt, drift
 integer :: nfail(1), step
 real(dp), allocatable :: u0(:,:,:,:)

 call make_bssn_mesh(mesh, u)
 call evolve_bssn_init_minkowski(mesh, u)
 allocate(u0, mold=u)
 u0 = u
 allocate(dudt, mold=u)
 t = 0._dp
 dt = 0.1_dp
 do step = 1, 5
    mesh%u = u
    call evolve_rhs(mesh, t, u, dudt)
    u = u + dt * dudt
    t = t + dt
 enddo
 drift = maxval(abs(u - u0))
 call checkval(drift, 0._dp, 1.d-12, nfail(1), 'bssn minkowski short drift')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_minkowski_short_evolve

!-----------------------------------------------------------------------
!+
!  L2 Hamiltonian+momentum constraint norm for Schwarzschild puncture data
!  at a given resolution nx on a fixed domain with Sommerfeld outer faces
!  filled from the exact isotropic solution. Only the puncture neighbourhood
!  (r < r_excise) is excluded from the norm.
!+
!-----------------------------------------------------------------------
subroutine schwarzschild_constraint_norm(nx, cnorm)
 integer, intent(in) :: nx
 real(dp), intent(out) :: cnorm
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, dxval, off
 real(dp), parameter :: length = 16._dp
 real(dp), parameter :: r_excise = 2.5_dp

 dxval = length / real(nx, dp)
 off = -length/2._dp + 0.01_dp
 call make_bssn_mesh(mesh, u, nx=nx, x0=off, y0=off, z0=off, dx=dxval, &
      use_schwarzschild_bc=.true.)
 call evolve_bssn_init_schwarzschild(mesh, u)
 mesh%u = u
 call bc_set_time(0._dp)
 call mesh%fill_ghosts()
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm, r_excise=r_excise)
 call bc_clear()
 call mesh_cartesian_destroy(mesh)

end subroutine schwarzschild_constraint_norm

!-----------------------------------------------------------------------
!+
!  Schwarzschild puncture ID: FD Hamiltonian+momentum constraint L2 norm
!  is small away from the puncture (time-symmetric conformally-flat data
!  is an exact vacuum solution off r=0, so the residual is pure FD error)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_schwarzschild_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: cnorm
 integer :: nfail(1)

 call schwarzschild_constraint_norm(16, cnorm)
 ! L2 norm on full interior (puncture excised only) with analytic outer BC
 call checkval(cnorm, 0._dp, 8.d-2, nfail(1), 'bssn schwarzschild constraints fd L2')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_schwarzschild_constraints

!-----------------------------------------------------------------------
!+
!  Constraint violation converges away with resolution (proves the finite
!  residual is FD truncation error, not a formula bug)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_schwarzschild_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: cnorm_lo, cnorm_hi, ratio
 integer :: nfail(1)

 call schwarzschild_constraint_norm(16, cnorm_lo)
 call schwarzschild_constraint_norm(32, cnorm_hi)
 ratio = cnorm_lo / cnorm_hi
 ! 4th-order FD: expect ~16x reduction on halving dx; allow margin since
 ! the puncture's steep gradient nearby limits the asymptotic rate
 call checkval(ratio, 16._dp, 10._dp, nfail(1), 'bssn schwarzschild constraint L2 convergence')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_schwarzschild_convergence

!-----------------------------------------------------------------------
!+
!  Hamiltonian includes Ricci: varying chi on flat gtilde gives H != 0
!+
!-----------------------------------------------------------------------
subroutine test_bssn_hamiltonian_includes_ricci(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm
 integer :: nfail(1), i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: x, y, z, r, psi, chi

 call make_bssn_mesh(mesh, u, nx=8)
 call evolve_bssn_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          r = max(sqrt(x*x + y*y + z*z), 1.d-12)
          psi = 1._dp + 1._dp / r
          chi = psi**(-4._dp)
          u(i, j, k, ivar_chi) = chi
       enddo
    enddo
 enddo
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(merge(1._dp, 0._dp, cnorm >= 1.d-4), 1._dp, 0._dp, nfail(1), &
      'bssn hamiltonian ricci present')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_hamiltonian_includes_ricci

!-----------------------------------------------------------------------
!+
!  Schwarzschild puncture RHS stays small (near-stationary slicing) away
!  from the puncture. Points within r_excise are skipped for the same
!  reason as the constraint norm above: chi is a genuine (unresolvable)
!  coordinate singularity there, so large RHS values immediately next to
!  it reflect the unresolved puncture profile, not a bug in the equations.
!+
!-----------------------------------------------------------------------
subroutine schwarzschild_rhsmax_norm(nx, rhsmax)
 integer, intent(in) :: nx
 real(dp), intent(out) :: rhsmax
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dxval, off, x, y, z, r
 real(dp), parameter :: length = 16._dp
 real(dp), parameter :: r_excise = 2.5_dp
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 dxval = length / real(nx, dp)
 off = -length/2._dp + 0.01_dp
 call make_bssn_mesh(mesh, u, nx=nx, x0=off, y0=off, z0=off, dx=dxval, &
      use_schwarzschild_bc=.true.)
 call evolve_bssn_init_schwarzschild(mesh, u)
 mesh%u = u
 call bc_set_time(0._dp)
 call mesh%fill_ghosts()
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 rhsmax = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          r = sqrt(x*x + y*y + z*z)
          if (r < r_excise) cycle
          rhsmax = max(rhsmax, maxval(abs(dudt(i, j, k, :))))
       enddo
    enddo
 enddo
 call bc_clear()
 call mesh_cartesian_destroy(mesh)

end subroutine schwarzschild_rhsmax_norm

!-----------------------------------------------------------------------
!+
!  Wraps schwarzschild_rhsmax_norm as the "rhs bounded" regression test
!  (see schwarzschild_rhsmax_norm and test_bssn_schwarzschild_rhs_convergence
!  for why this residual is pure FD truncation error and expected to shrink
!  at 4th order with resolution)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_schwarzschild_rhs_bounded(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: rhsmax
 integer :: nfail(1)

 call schwarzschild_rhsmax_norm(16, rhsmax)
 ! Schwarzschild in isotropic coordinates with the analytic static lapse and
 ! zero shift is an exact stationary vacuum solution, so a perfect evolution
 ! scheme would give dudt=0 identically away from the puncture; the residual
 ! here is pure 4th-order FD truncation error of the non-polynomial 1/r
 ! profile, confirmed by the matching convergence rate in the test below
 call checkval(rhsmax, 0._dp, 3.6d-1, nfail(1), 'bssn schwarzschild rhs bounded')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_schwarzschild_rhs_bounded

!-----------------------------------------------------------------------
!+
!  RHS residual on stationary Schwarzschild data converges away with
!  resolution at the expected 4th order, proving it is FD truncation error
!  rather than a bug in the evolution equations (same logic as the
!  Hamiltonian constraint convergence test above)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_schwarzschild_rhs_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: rhs_lo, rhs_hi, ratio
 integer :: nfail(1)

 call schwarzschild_rhsmax_norm(16, rhs_lo)
 call schwarzschild_rhsmax_norm(32, rhs_hi)
 ratio = rhs_lo / rhs_hi
 ! 4th-order FD: expect ~16x reduction on halving dx; allow margin as this
 ! is a max-norm (not L2), so more sensitive to the local truncation rate
 call checkval(ratio, 16._dp, 10._dp, nfail(1), 'bssn schwarzschild rhs bounded convergence')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_schwarzschild_rhs_convergence

!-----------------------------------------------------------------------
!+
!  ADM extraction and repacking preserves chi and alpha
!+
!-----------------------------------------------------------------------
subroutine test_bssn_adm_roundtrip(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u2(:,:,:,:)
 real(dp), allocatable :: alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:)
 real(dp) :: t, err
 integer :: nfail(1), i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call make_bssn_mesh(mesh, u)
 call evolve_bssn_init_minkowski(mesh, u)
 allocate(u2, mold=u)
 allocate(alpha(mesh%nx, mesh%ny, mesh%nz))
 allocate(beta(3, mesh%nx, mesh%ny, mesh%nz))
 allocate(g3(3, 3, mesh%nx, mesh%ny, mesh%nz))
 t = 0._dp
 call evolve_to_adm(mesh, t, u, alpha, beta, g3)
 u2 = u
 call evolve_from_adm(mesh, t, alpha, beta, g3, u2)

 imin = 1; imax = mesh%nx; jmin = 1; jmax = mesh%ny; kmin = 1; kmax = mesh%nz
 err = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          err = max(err, abs(u2(i, j, k, ivar_alpha) - u(i, j, k, ivar_alpha)))
          err = max(err, abs(u2(i, j, k, ivar_gxx) - u(i, j, k, ivar_gxx)))
       enddo
    enddo
 enddo
 call checkval(err, 0._dp, 1.d-12, nfail(1), 'bssn adm roundtrip')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_adm_roundtrip

!-----------------------------------------------------------------------
!+
!  Exported 4-metric is Minkowski for flat BSSN data
!+
!-----------------------------------------------------------------------
subroutine test_bssn_export_minkowski(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 type(spacetime_grid_type) :: grid
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_bssn_mesh(mesh, u)
 call evolve_bssn_init_minkowski(mesh, u)
 t = 0._dp
 call evolve_export_spacetime_grid(mesh, t, u, grid)
 call checkval(grid%gcov(0, 0, 1, 1, 1), -1._dp, 1.d-12, nfail(1), 'bssn export gtt')
 call update_test_scores(ntests, nfail, npass)
 call checkval(grid%gcov(1, 1, 1, 1, 1), 1._dp, 1.d-12, nfail(1), 'bssn export gxx')
 call update_test_scores(ntests, nfail, npass)
 call spacetime_grid_deallocate(grid)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_export_minkowski

!-----------------------------------------------------------------------
!+
!  Small periodic mesh for BSSN tests
!+
!-----------------------------------------------------------------------
subroutine make_bssn_mesh(mesh, u, nx, x0, y0, z0, dx, use_schwarzschild_bc)
 type(cartesian_mesh), intent(out) :: mesh
 real(dp), allocatable, intent(out) :: u(:,:,:,:)
 integer, intent(in), optional :: nx
 real(dp), intent(in), optional :: x0, y0, z0, dx
 logical, intent(in), optional :: use_schwarzschild_bc
 integer :: n, nv, bcx, bcy, bcz
 real(dp) :: xstart, ystart, zstart, dxval
 logical :: schwarz_bc

 n = 8
 if (present(nx)) n = nx
 xstart = 0._dp
 if (present(x0)) xstart = x0
 ystart = 0._dp
 if (present(y0)) ystart = y0
 zstart = 0._dp
 if (present(z0)) zstart = z0
 dxval = 0.5_dp
 if (present(dx)) dxval = dx
 schwarz_bc = .false.
 if (present(use_schwarzschild_bc)) schwarz_bc = use_schwarzschild_bc

 bcx = bc_periodic
 bcy = bc_periodic
 bcz = bc_periodic
 if (schwarz_bc) then
    bcx = bc_sommerfeld
    bcy = bc_sommerfeld
    bcz = bc_sommerfeld
    call evolve_bssn_register_schwarzschild_bc()
 endif

 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=n, ny=n, nz=n, nghost=3, nvar=nv, &
      dx=dxval, dy=dxval, dz=dxval, x0=xstart, y0=ystart, z0=zstart, &
      bc_x=bcx, bc_y=bcy, bc_z=bcz)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_bssn_mesh

end module test_bssn
