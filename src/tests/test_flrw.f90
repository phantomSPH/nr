!--------------------------------------------------------------------------!
! NR code — FLRW cosmology with a matter source
!--------------------------------------------------------------------------!
module test_flrw
!
! Spatially flat dust (Einstein-de Sitter) FLRW on a periodic box, the
! setup of Magnall et al. (2023). With the harmonic-type slicing
! d_t alpha = -(1/3) alpha^2 K and zero shift, coordinate time is the
! conformal time eta and alpha = a, with the exact solution
!
!   a(eta) = (eta/eta0)^2,  rho = rho0 a^-3,  eta0 = 2/H0,  rho0 = 3 H0^2/(8 pi)
!
! The dust is at rest with respect to the slicing, so its conserved
! density sqrt(gamma) rho stays fixed and rho = rho0 chi^(3/2); the source
! T_munu = rho n_mu n_nu (n_mu = (-alpha,0,0,0)) is recomputed from the
! state at every Runge-Kutta stage.
!
! :References: Magnall et al. (2023), Phys. Rev. D 108, 103534
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, nr_evolve, nr_options,
!                matter_source, bssn_layout, integrators, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_from_adm, evolve_constraints
 use nr_options, only: lapse_gauge, harmonic_f, bssn_eta, eps_diss
 use matter_source, only: set_tmunu_source, clear_tmunu_source
 use bssn_layout, only: ivar_chi, ivar_alpha
 use integrators, only: rk4_step_mesh
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_flrw_all

 private

 real(dp), parameter :: pi = 3.141592653589793_dp
 ! initial Hubble rate in units of the box size (Magnall et al. 2023: H L = 10.55)
 real(dp), parameter :: hubble0 = 10.5535_dp
 real(dp), parameter :: eta0 = 2._dp / hubble0
 real(dp), parameter :: rho0 = 3._dp * hubble0**2 / (8._dp * pi)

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

 write(*,'(/,a)') '--> testing FLRW dust cosmology'
 saved_lapse = lapse_gauge
 saved_f = harmonic_f
 saved_eta = bssn_eta
 saved_eps = eps_diss
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp / 3._dp
 bssn_eta = 0._dp
 eps_diss = 0._dp

 call test_flrw_dust(ntests, npass)

 lapse_gauge = saved_lapse
 harmonic_f = saved_f
 bssn_eta = saved_eta
 eps_diss = saved_eps
 call clear_tmunu_source()

end subroutine test_flrw_all

!-----------------------------------------------------------------------
!+
!  Dust FLRW with BSSN: scale factor and lapse against the exact solution,
!  4th-order convergence in the timestep, and the Hamiltonian constraint
!+
!-----------------------------------------------------------------------
subroutine test_flrw_dust(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: erra(2), erralpha(2), cnorm
 integer :: ires, nfail(1), ierr
 integer, parameter :: nsteps(2) = (/20, 40/)

 call set_formulation('bssn', ierr=ierr)
 do ires = 1, 2
    call evolve_flrw_dust(nsteps(ires), erra(ires), erralpha(ires), cnorm)
    write(*,'(a,i3,a,es10.3,a,es10.3,a,es10.3)') '   nsteps = ', nsteps(ires), &
         '  error in a = ', erra(ires), '  error in alpha = ', erralpha(ires), &
         '  constraints/16 pi rho = ', cnorm
 enddo
 call checkval(erra(2), 0._dp, 6.1e-7_dp, nfail(1), 'flrw dust scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(erralpha(2), 0._dp, 5.8e-7_dp, nfail(1), 'flrw dust lapse = scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(erra(1)/erra(2), 16._dp, 1.7e-2_dp, nfail(1), 'flrw dust 4th order in dt')
 call update_test_scores(ntests, nfail, npass)
 call checkval(cnorm, 0._dp, 7.3e-7_dp, nfail(1), 'flrw dust hamiltonian constraint')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_flrw_dust

!-----------------------------------------------------------------------
!+
!  Evolve dust FLRW from eta0 to 2 eta0 (a = 1 to 4) in nsteps RK4 steps,
!  returning the relative errors in a and alpha and the final constraint
!  norm relative to 16 pi rho
!+
!-----------------------------------------------------------------------
subroutine evolve_flrw_dust(nsteps, erra, erralpha, cnorm)
 integer, intent(in) :: nsteps
 real(dp), intent(out) :: erra, erralpha, cnorm
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:), alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:)
 real(dp) :: t, dt, t_final, a_exact, a_num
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
 t = eta0
 call evolve_from_adm(mesh, t, alpha, beta, g3, u, kij)

 t_final = 2._dp * eta0
 dt = (t_final - t) / nsteps
 do istep = 1, nsteps
    call rk4_step_mesh(mesh, t, dt, u, flrw_dust_rhs, u_new)
    u = u_new
    t = t + dt
 enddo

 a_exact = (t / eta0)**2
 a_num = u(1, 1, 1, ivar_chi)**(-0.5_dp)
 erra = abs(a_num - a_exact) / a_exact
 erralpha = abs(u(1, 1, 1, ivar_alpha) - a_exact) / a_exact
 call set_dust_source(mesh, u)
 call evolve_constraints(mesh, t, u, cnorm)
 cnorm = cnorm / (16._dp * pi * rho0 * a_exact**(-3))

 deallocate(u, u_new)
 call mesh_cartesian_destroy(mesh)

end subroutine evolve_flrw_dust

!-----------------------------------------------------------------------
!+
!  RHS with the dust source recomputed from the current state
!+
!-----------------------------------------------------------------------
subroutine flrw_dust_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 call set_dust_source(mesh, u)
 call evolve_rhs(mesh, t, u, dudt)

end subroutine flrw_dust_rhs

!-----------------------------------------------------------------------
!+
!  Comoving dust: rho = rho0 chi^(3/2) (constant sqrt(gamma) rho) and
!  T_munu = rho n_mu n_nu with n_mu = (-alpha, 0, 0, 0) for zero shift
!+
!-----------------------------------------------------------------------
subroutine set_dust_source(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: tmunu(:,:,:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(tmunu(0:3, 0:3, imin:imax, jmin:jmax, kmin:kmax))
 tmunu = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          tmunu(0, 0, i, j, k) = rho0 * u(i, j, k, ivar_chi)**1.5_dp * u(i, j, k, ivar_alpha)**2
       enddo
    enddo
 enddo
 call set_tmunu_source(tmunu)

end subroutine set_dust_source

end module test_flrw
