!--------------------------------------------------------------------------!
! NR code — vacuum BSSN evolution tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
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
! :Dependencies: kinds, mesh_cartesian, nr_evolve, evolve_conformal, conformal_layout, nr_options, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic, bc_sommerfeld, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints, &
      evolve_to_adm, evolve_from_adm, evolve_export_spacetime_grid
 use metric_analytic, only: metric_schwarzschild_analytic_ders
 use evolve_conformal, only: conformal_init_minkowski, conformal_init_schwarzschild, &
      conformal_register_schwarzschild_bc
 use awa_initial_data, only: awa_init_gauge_wave, awa_prepare_mesh, awa_init_gowdy_expanding
 use awa_analytic, only: awa_gowdy_bssn_gam_dt, awa_gowdy_t0, awa_domain_length, awa_mesh_origin
 use boundary_conditions, only: bc_clear, bc_set_time
 use conformal_layout, only: conformal_nvars, iconf_bssn, ivar_alpha, ivar_gxx, ivar_chi, ivar_Gamx, ivar_Gamy, ivar_Gamz
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_deallocate
 use nr_options, only: eps_diss, fd_order, bssn_eta, lapse_gauge, prescribed_lapse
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
 call test_bssn_gauge_wave_constraints(ntests, npass)
 call test_bssn_gowdy_gam_rhs(ntests, npass)
 call test_bssn_export_derivs(ntests, npass)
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
 call checkval(real(nv, kind=dp), real(conformal_nvars(iconf_bssn), kind=dp), 0._dp, nfail(1), 'bssn nvars')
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
 call conformal_init_minkowski(mesh, u)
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
 call conformal_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-12, nfail(1), 'bssn minkowski constraints')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_minkowski_constraints

!-----------------------------------------------------------------------
!+
!  AwA gauge-wave IC has K_ij != 0: Hamiltonian and momentum constraints
!  should be small (exercises the full constraint evaluation, not just K=0)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_gauge_wave_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, dxval, amplitude, kx
 integer :: nfail(1)
 real(dp), parameter :: awa_len = 6.283185307179586_dp

 amplitude = 0.01_dp
 kx = 1._dp
 dxval = awa_len / 32._dp
 call make_bssn_mesh(mesh, u, nx=32, dx=dxval)
 call awa_init_gauge_wave(mesh, u, 'bssn', t=0._dp, amplitude=amplitude, kx=kx)
 call awa_prepare_mesh(mesh, u, 'bssn')
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.7d-7, nfail(1), 'bssn gauge wave constraints small')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_gauge_wave_constraints

!-----------------------------------------------------------------------
!+
!  Gowdy IC: BSSN Gamma^i RHS matches the analytic time derivative
!  (Yamamoto et al. chi-BSSN eq. 18; beta = 0, prescribed Gowdy lapse)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_gowdy_gam_rhs(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dx, x0, x, y, z, err, dtx, dty, dtz, saved_eta
 character(len=32) :: saved_lapse, saved_prescribed
 integer :: nfail(1), i, j, k, imin, imax, jmin, jmax, kmin, kmax, n

 saved_eta = bssn_eta
 saved_lapse = lapse_gauge
 saved_prescribed = prescribed_lapse
 bssn_eta = 0._dp
 lapse_gauge = 'prescribed'
 prescribed_lapse = 'gowdy'

 dx = awa_domain_length / 64._dp
 x0 = awa_mesh_origin(dx)
 call make_bssn_mesh(mesh, u, nx=64, x0=x0, y0=x0, z0=x0, dx=dx)
 call awa_init_gowdy_expanding(mesh, u, 'bssn', t=awa_gowdy_t0)
 call awa_prepare_mesh(mesh, u, 'bssn')
 mesh%u = u
 t = awa_gowdy_t0
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 err = 0._dp
 n = 0
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          call awa_gowdy_bssn_gam_dt(t, z, dtx, dty, dtz)
          err = err + (dudt(i, j, k, ivar_Gamx) - dtx)**2 &
               + (dudt(i, j, k, ivar_Gamy) - dty)**2 &
               + (dudt(i, j, k, ivar_Gamz) - dtz)**2
          n = n + 3
       enddo
    enddo
 enddo
 err = sqrt(err / real(n, dp))
 call checkval(err, 0._dp, 2.1d-5, nfail(1), 'bssn gowdy gamma rhs')
 call update_test_scores(ntests, nfail, npass)

 bssn_eta = saved_eta
 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed
 deallocate(dudt, u)
 call mesh_cartesian_destroy(mesh)

end subroutine test_bssn_gowdy_gam_rhs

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
 call conformal_init_minkowski(mesh, u)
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
 call conformal_init_schwarzschild(mesh, u)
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
 call checkval(cnorm, 0._dp, 3.0d-4, nfail(1), 'bssn schwarzschild constraints fd L2')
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

 ! use the 32/64 pair rather than 16/32: at nx=16 the puncture's steep
 ! gradient is still close to the excision radius relative to the grid
 ! spacing, so the coarsest step has not yet reached the asymptotic
 ! 4th-order regime, while 32/64 gives a clean, resolution-independent rate
 call schwarzschild_constraint_norm(32, cnorm_lo)
 call schwarzschild_constraint_norm(64, cnorm_hi)
 ratio = cnorm_lo / cnorm_hi
 ! 4th-order FD: expect ~16x reduction on halving dx
 call checkval(ratio, 16._dp, 9.3d-2, nfail(1), 'bssn schwarzschild constraint L2 convergence')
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
 call conformal_init_minkowski(mesh, u)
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
!  L2 norm of the RHS residual on stationary Schwarzschild puncture data,
!  restricted to the geometric sector (chi, gtilde_ij, K, Atilde_ij,
!  Gammatilde^i). The shift variables are excluded because their RHS is
!  eta*(Gammatilde^i - beta^i), a genuine O(1) gauge-driver transient for
!  beta=0 initial data, not an FD truncation error, so it never converges
!  away with resolution and would swamp a combined norm. Points within
!  r_excise are skipped as chi is a genuine (unresolvable) coordinate
!  singularity there, so large residuals immediately next to it reflect
!  the unresolved puncture profile, not a bug in the equations.
!+
!-----------------------------------------------------------------------
subroutine schwarzschild_rhs_l2_norm(nx, rhsl2)
 integer, intent(in) :: nx
 real(dp), intent(out) :: rhsl2
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dxval, off, x, y, z, r
 real(dp), parameter :: length = 16._dp
 real(dp), parameter :: r_excise = 2.5_dp
 integer, parameter :: n_geom = 17
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, npts

 dxval = length / real(nx, dp)
 off = -length/2._dp + 0.01_dp
 call make_bssn_mesh(mesh, u, nx=nx, x0=off, y0=off, z0=off, dx=dxval, &
      use_schwarzschild_bc=.true.)
 call conformal_init_schwarzschild(mesh, u)
 mesh%u = u
 call bc_set_time(0._dp)
 call mesh%fill_ghosts()
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 rhsl2 = 0._dp
 npts = 0
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          r = sqrt(x*x + y*y + z*z)
          if (r < r_excise) cycle
          rhsl2 = rhsl2 + sum(dudt(i, j, k, 1:n_geom)**2)
          npts = npts + 1
       enddo
    enddo
 enddo
 rhsl2 = sqrt(rhsl2 / real(npts*n_geom, dp))
 call bc_clear()
 call mesh_cartesian_destroy(mesh)

end subroutine schwarzschild_rhs_l2_norm

!-----------------------------------------------------------------------
!+
!  Wraps schwarzschild_rhs_l2_norm as the "rhs residual" regression test
!  (see schwarzschild_rhs_l2_norm and test_bssn_schwarzschild_rhs_convergence
!  for why this residual is pure FD truncation error and expected to shrink
!  at 4th order with resolution)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_schwarzschild_rhs_bounded(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: rhsl2
 integer :: nfail(1)

 call schwarzschild_rhs_l2_norm(16, rhsl2)
 ! Schwarzschild in isotropic coordinates with the analytic static lapse and
 ! zero shift is an exact stationary vacuum solution, so a perfect evolution
 ! scheme would give dudt=0 identically away from the puncture; the residual
 ! here is pure 4th-order FD truncation error of the non-polynomial 1/r
 ! profile, confirmed by the matching convergence rate in the test below
 call checkval(rhsl2, 0._dp, 3.6d-5, nfail(1), 'bssn schwarzschild rhs residual small')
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

 ! use the 32/64 pair for the same reason as the constraint convergence
 ! test above: the coarsest step is not yet in the asymptotic regime
 call schwarzschild_rhs_l2_norm(32, rhs_lo)
 call schwarzschild_rhs_l2_norm(64, rhs_hi)
 ratio = rhs_lo / rhs_hi
 ! 4th-order FD: expect ~16x reduction on halving dx
 call checkval(ratio, 16._dp, 6.7d-2, nfail(1), 'bssn schwarzschild rhs residual convergence')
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
 call conformal_init_minkowski(mesh, u)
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
 call conformal_init_minkowski(mesh, u)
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
!  Exported 4-metric derivatives converge at 4th order to the analytic
!  derivatives of isotropic Schwarzschild (including one-sided stencils
!  at the non-periodic faces)
!+
!-----------------------------------------------------------------------
subroutine test_bssn_export_derivs(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 type(spacetime_grid_type) :: grid
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, x, y, z, dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3), err(2), dx(2)
 integer :: nfail(2), ires, n, i, j, k, d
 real(dp), parameter :: xmin = 2._dp, length = 1.5_dp

 t = 0._dp
 do ires = 1, 2
    n = 16*ires
    dx(ires) = length/(n - 1)
    call make_bssn_mesh(mesh, u, nx=n, x0=xmin, y0=xmin, z0=xmin, dx=dx(ires), use_schwarzschild_bc=.true.)
    call conformal_init_schwarzschild(mesh, u)
    call evolve_export_spacetime_grid(mesh, t, u, grid)
    err(ires) = 0._dp
    do k = 1, n
       do j = 1, n
          do i = 1, n
             call mesh%coord(i, j, k, x, y, z)
             call metric_schwarzschild_analytic_ders(x, y, z, dg, d2g)
             do d = 1, 3
                err(ires) = max(err(ires), maxval(abs(grid%metricderivs(:, :, d, i, j, k) - dg(:, :, d))))
             enddo
          enddo
       enddo
    enddo
    call spacetime_grid_deallocate(grid)
    call mesh_cartesian_destroy(mesh)
    call bc_clear()
 enddo
 call checkval(err(2), 0._dp, 1.9e-7_dp, nfail(1), 'bssn export metric derivs')
 call checkval(err(1)/err(2), (dx(1)/dx(2))**4, 4.7e-2_dp, nfail(2), 'bssn export derivs 4th order')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_bssn_export_derivs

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
    call conformal_register_schwarzschild_bc()
 endif

 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=n, ny=n, nz=n, nghost=3, nvar=nv, &
      dx=dxval, dy=dxval, dz=dxval, x0=xstart, y0=ystart, z0=zstart, &
      bc_x=bcx, bc_y=bcy, bc_z=bcz)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_bssn_mesh

end module test_bssn
