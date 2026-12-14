!--------------------------------------------------------------------------!
! NR code — FLRW cosmology with a matter source
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_flrw
!
! Spatially flat FLRW on a periodic box, as in Magnall et al. (2023), for
! dust and for a radiation-dominated gamma = 4/3 fluid, with each of the
! formulations with matter sources (BSSN, Z4c, CCZ4, GHG). With the harmonic-type
! slicing d_t alpha = -(1/3) alpha^2 K and zero shift, coordinate time is the
! conformal time eta and alpha = a.
!
! The fluid is at rest with respect to the slicing, as SPH particles are in
! FLRW, so each element keeps its conserved density rho* = sqrt(gamma) rho
! and entropy K = P/rho^(4/3); the primitives follow from the metric,
!
!   rho = rho* / sqrt(gamma),  P = K rho^(4/3),
!   T_munu = (rho + 3P + P) n_mu n_nu + P g_munu,  n_mu = (-alpha,0,0,0)
!
! and T_munu is rebuilt from the state at every Runge-Kutta stage. The rest
! mass density C_m = rho a^3 and the radiation density C_r = 3P a^4 are
! constant, and the Friedmann equation a'^2 = (8 pi/3)(C_m a + C_r) gives
! the exact solution a(eta) = (2 pi/3) C_m eta^2 + sqrt(8 pi C_r/3) eta.
!
! :References: Magnall et al. (2023), Phys. Rev. D 108, 103534
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, nr_evolve, nr_options,
!                matter_source, integrators, matrix_utils, nr_api, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_from_adm, evolve_to_adm, &
      evolve_constraints
 use nr_options, only: lapse_gauge, harmonic_f, bssn_eta, eps_diss, evolve_formulation, courant
 use matter_source, only: set_tmunu_source, clear_tmunu_source
 use integrators, only: rk4_step_mesh
 use matrix_utils, only: det3
 use nr_api, only: nr_init, nr_evolve_to, nr_get_metric, nr_finalise
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_flrw_all

 private

 real(dp), parameter :: pi = 3.141592653589793_dp
 ! initial Hubble rate in units of the box size (Magnall et al. 2023: H L = 10.55)
 real(dp), parameter :: hubble0 = 10.5535_dp
 ! total energy density at a = 1
 real(dp), parameter :: rhotot0 = 3._dp * hubble0**2 / (8._dp * pi)
 ! final scale factor of the runs
 real(dp), parameter :: a_final = 4._dp

 ! conserved density rho* and entropy K = P/rho^(4/3) of the fluid elements,
 ! and the constants C_m = rho a^3 and C_r = 3 P a^4 of the exact solution
 real(dp) :: rhostar, entropy, cm, cr

contains

!-----------------------------------------------------------------------
!+
!  Run the FLRW tests
!+
!-----------------------------------------------------------------------
subroutine test_flrw_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 character(len=32) :: saved_lapse
 real(dp) :: saved_f, saved_eta, saved_eps
 integer :: ierr, iform
 character(len=4), parameter :: forms(4) = ['bssn', 'z4c ', 'ccz4', 'ghg ']
 ! tolerances on the errors in a, alpha, the convergence order and the constraints
 real(dp), parameter :: tol_dust(4, 4) = reshape([6.1e-7_dp, 5.8e-7_dp, 1.7e-2_dp, 7.3e-7_dp, &
      6.9e-7_dp, 4.1e-7_dp, 6.7e-2_dp, 8.3e-7_dp, 1.67e-6_dp, 2.08e-6_dp, 7.6e-2_dp, 1.08e-5_dp, &
      9.8e-6_dp, 1.01e-5_dp, 7.0e-3_dp, 5.49e-5_dp], [4, 4])
 real(dp), parameter :: tol_rad(4, 4) = reshape([4.3e-6_dp, 6.9e-6_dp, 0.194_dp, 2.8e-8_dp, &
      4.23e-6_dp, 6.82e-6_dp, 0.196_dp, 6.0e-9_dp, 4.23e-6_dp, 6.81e-6_dp, 0.195_dp, 8.0e-8_dp, &
      4.68e-5_dp, 4.75e-5_dp, 0.132_dp, 3.17e-4_dp], [4, 4])

 write(*,'(/,a)') '--> testing FLRW cosmology'
 saved_lapse = lapse_gauge
 saved_f = harmonic_f
 saved_eta = bssn_eta
 saved_eps = eps_diss
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp / 3._dp
 bssn_eta = 0._dp
 eps_diss = 0._dp
 ! dust, and radiation-dominated with a rest mass fraction of 1e-3 at a = 1,
 ! for each formulation with matter sources
 do iform = 1, size(forms)
    call set_formulation(trim(forms(iform)), ierr=ierr)
    call test_flrw_fluid(trim(forms(iform))//' dust', 0._dp, tol_dust(:, iform), ntests, npass)
    call test_flrw_fluid(trim(forms(iform))//' radiation', 0.999_dp, tol_rad(:, iform), ntests, npass)
 enddo
 call test_flrw_api(ntests, npass)

 lapse_gauge = saved_lapse
 harmonic_f = saved_f
 bssn_eta = saved_eta
 eps_diss = saved_eps
 call clear_tmunu_source()

end subroutine test_flrw_all

!-----------------------------------------------------------------------
!+
!  FLRW with a given radiation fraction of the energy density at a = 1:
!  scale factor and lapse against the exact solution, 4th-order convergence
!  in the timestep, and the Hamiltonian constraint. tol holds the tolerances
!  for these four checks
!+
!-----------------------------------------------------------------------
subroutine test_flrw_fluid(label, frad, tol, ntests, npass)
 character(len=*), intent(in) :: label
 real(dp), intent(in) :: frad, tol(4)
 integer, intent(inout) :: ntests, npass
 real(dp) :: erra(2), erralpha(2), cnorm
 integer :: ires, nfail(1)
 integer, parameter :: nsteps(2) = (/20, 40/)

 ! constants of the exact solution and the fluid element properties
 cm = (1._dp - frad) * rhotot0
 cr = frad * rhotot0
 rhostar = cm
 entropy = (cr / 3._dp) / cm**(4._dp/3._dp)
 do ires = 1, 2
    call evolve_flrw(nsteps(ires), erra(ires), erralpha(ires), cnorm)
    write(*,'(3x,a,a,i3,a,es10.3,a,es10.3,a,es10.3)') label, ': nsteps = ', nsteps(ires), &
         '  error in a = ', erra(ires), '  error in alpha = ', erralpha(ires), &
         '  constraints/16 pi rho = ', cnorm
 enddo
 call checkval(erra(2), 0._dp, tol(1), nfail(1), 'flrw '//label//' scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(erralpha(2), 0._dp, tol(2), nfail(1), 'flrw '//label//' lapse = scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(erra(1)/erra(2), 16._dp, tol(3), nfail(1), 'flrw '//label//' 4th order in dt')
 call update_test_scores(ntests, nfail, npass)
 call checkval(cnorm, 0._dp, tol(4), nfail(1), 'flrw '//label//' hamiltonian constraint')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_flrw_fluid

!-----------------------------------------------------------------------
!+
!  Dust FLRW driven through nr_api as a host code would drive it, with
!  T_munu returned by a host routine for the metric of each RK stage:
!  error in a and 4th-order convergence as the Courant number is halved
!+
!-----------------------------------------------------------------------
subroutine test_flrw_api(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 4
 real(dp) :: alpha(n, n, n), beta(3, n, n, n), g3(3, 3, n, n, n), kij(3, 3, n, n, n)
 real(dp) :: gcov(0:3, 0:3, n, n, n), gcon(0:3, 0:3, n, n, n), sqrtg(n, n, n)
 real(dp) :: dgcov(0:3, 0:3, 3, n, n, n), erra(2), saved_courant, t_end
 character(len=32) :: saved_form
 integer :: ires, ierr, i, nfail(1)

 saved_form = evolve_formulation
 saved_courant = courant
 evolve_formulation = 'bssn'
 cm = rhotot0
 cr = 0._dp
 rhostar = cm
 entropy = 0._dp
 alpha = 1._dp
 beta = 0._dp
 g3 = 0._dp
 kij = 0._dp
 do i = 1, 3
    g3(i, i, :, :, :) = 1._dp
    kij(i, i, :, :, :) = -hubble0
 enddo
 t_end = eta_exact(a_final)
 do ires = 1, 2
    courant = 0.1_dp / ires
    call nr_init([n, n, n], [0._dp, 0._dp, 0._dp], [1._dp/n, 1._dp/n, 1._dp/n], eta_exact(1._dp), &
         alpha, beta, g3, kij, api_dust_tmunu, ierr)
    call nr_evolve_to(t_end)
    call nr_get_metric(gcov, gcon, sqrtg, dgcov)
    erra(ires) = abs(gcov(1, 1, 1, 1, 1)**0.5_dp - a_exact(t_end)) / a_exact(t_end)
    write(*,'(3x,a,f5.2,a,es10.3)') 'bssn dust via nr_api: courant = ', courant, '  error in a = ', erra(ires)
 enddo
 call nr_finalise()
 call checkval(erra(2), 0._dp, 3.0e-5_dp, nfail(1), 'flrw nr_api dust scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(erra(1)/erra(2), 16._dp, 4.1e-2_dp, nfail(1), 'flrw nr_api dust 4th order in dt')
 call update_test_scores(ntests, nfail, npass)
 evolve_formulation = saved_form
 courant = saved_courant

end subroutine test_flrw_api

!-----------------------------------------------------------------------
!+
!  Host routine for test_flrw_api: dust at rest with fixed rho*, so
!  rho = rho* / sqrt(gamma) and T_00 = rho alpha^2 (zero shift)
!+
!-----------------------------------------------------------------------
subroutine api_dust_tmunu(t, gcov, metricderivs, tmunu)
 real(dp), intent(in) :: t, gcov(0:, 0:, :, :, :), metricderivs(0:, 0:, :, :, :, :)
 real(dp), intent(out) :: tmunu(0:, 0:, :, :, :)
 integer :: i, j, k

 tmunu = 0._dp
 do k = 1, size(gcov, 5)
    do j = 1, size(gcov, 4)
       do i = 1, size(gcov, 3)
          tmunu(0, 0, i, j, k) = -gcov(0, 0, i, j, k) * rhostar / sqrt(det3(gcov(1:3, 1:3, i, j, k)))
       enddo
    enddo
 enddo

end subroutine api_dust_tmunu

!-----------------------------------------------------------------------
!+
!  Exact scale factor a(eta) and the conformal time at which a = a_target
!+
!-----------------------------------------------------------------------
real(dp) function a_exact(eta)
 real(dp), intent(in) :: eta

 a_exact = (2._dp * pi / 3._dp) * cm * eta**2 + sqrt(8._dp * pi * cr / 3._dp) * eta

end function a_exact

real(dp) function eta_exact(a_target)
 real(dp), intent(in) :: a_target
 real(dp) :: qa, qb

 qa = (2._dp * pi / 3._dp) * cm
 qb = sqrt(8._dp * pi * cr / 3._dp)
 eta_exact = (-qb + sqrt(qb**2 + 4._dp * qa * a_target)) / (2._dp * qa)

end function eta_exact

!-----------------------------------------------------------------------
!+
!  Evolve from a = 1 to a = a_final in nsteps RK4 steps, returning the
!  relative errors in a and alpha and the final constraint norm relative
!  to 16 pi times the total energy density
!+
!-----------------------------------------------------------------------
subroutine evolve_flrw(nsteps, erra, erralpha, cnorm)
 integer, intent(in) :: nsteps
 real(dp), intent(out) :: erra, erralpha, cnorm
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:), alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:)
 real(dp) :: t, dt, t_final, a_ex, a_num
 integer :: n, istep, i

 ! the solution is uniform, so a small periodic grid suffices
 n = 4
 call mesh_cartesian_init(mesh, nx=n, ny=n, nz=n, nghost=3, nvar=evolve_nvars(), &
      dx=1._dp/n, dy=1._dp/n, dz=1._dp/n, x0=0._dp, y0=0._dp, z0=0._dp)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)
 allocate(u_new, mold=mesh%u)
 u = 0._dp

 ! initial data at a = 1: alpha = 1, beta = 0, gamma_ij = delta_ij and
 ! K_ij = -(1/2 alpha) d_eta gamma_ij = -a' delta_ij = -H0 delta_ij
 allocate(alpha(n, n, n), beta(3, n, n, n), g3(3, 3, n, n, n), kij(3, 3, n, n, n))
 alpha = 1._dp
 beta = 0._dp
 g3 = 0._dp
 kij = 0._dp
 do i = 1, 3
    g3(i, i, :, :, :) = 1._dp
    kij(i, i, :, :, :) = -hubble0
 enddo
 t = eta_exact(1._dp)
 call evolve_from_adm(mesh, t, alpha, beta, g3, u, kij)

 t_final = eta_exact(a_final)
 dt = (t_final - t) / nsteps
 do istep = 1, nsteps
    call rk4_step_mesh(mesh, t, dt, u, flrw_fluid_rhs, u_new)
    u = u_new
    t = t + dt
 enddo

 ! a = det(gamma)^(1/6), from the ADM variables
 a_ex = a_exact(t)
 call evolve_to_adm(mesh, t, u, alpha, beta, g3)
 a_num = det3(g3(:, :, 1, 1, 1))**(1._dp/6._dp)
 erra = abs(a_num - a_ex) / a_ex
 erralpha = abs(alpha(1, 1, 1) - a_ex) / a_ex
 call set_fluid_source(mesh, u)
 call evolve_constraints(mesh, t, u, cnorm)
 cnorm = cnorm / (16._dp * pi * (cm / a_ex**3 + cr / a_ex**4))

 deallocate(u, u_new)
 call mesh_cartesian_destroy(mesh)

end subroutine evolve_flrw

!-----------------------------------------------------------------------
!+
!  RHS with the fluid source rebuilt from the current state
!+
!-----------------------------------------------------------------------
subroutine flrw_fluid_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 call set_fluid_source(mesh, u)
 call evolve_rhs(mesh, t, u, dudt)

end subroutine flrw_fluid_rhs

!-----------------------------------------------------------------------
!+
!  T_munu of fluid at rest in the slice (zero shift) with fixed rho* and
!  entropy: rho = rho* / sqrt(gamma), P = K rho^(4/3), energy density
!  rho + 3P, so T_00 = (rho + 3P) alpha^2 and T_ij = P gamma_ij
!+
!-----------------------------------------------------------------------
subroutine set_fluid_source(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: tmunu(:,:,:,:,:), alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:)
 real(dp) :: rho, pr
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(tmunu(0:3, 0:3, imin:imax, jmin:jmax, kmin:kmax))
 allocate(alpha(imin:imax, jmin:jmax, kmin:kmax), beta(3, imin:imax, jmin:jmax, kmin:kmax))
 allocate(g3(3, 3, imin:imax, jmin:jmax, kmin:kmax))
 call evolve_to_adm(mesh, 0._dp, u, alpha, beta, g3)
 tmunu = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          rho = rhostar / sqrt(det3(g3(:, :, i, j, k)))
          pr = entropy * rho**(4._dp/3._dp)
          tmunu(0, 0, i, j, k) = (rho + 3._dp * pr) * alpha(i, j, k)**2
          tmunu(1:3, 1:3, i, j, k) = pr * g3(:, :, i, j, k)
       enddo
    enddo
 enddo
 call set_tmunu_source(tmunu)

end subroutine set_fluid_source

end module test_flrw
