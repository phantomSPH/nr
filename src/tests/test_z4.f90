!--------------------------------------------------------------------------!
! NR code — Z4c and CCZ4 evolution tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_z4
!
! Tests of the Z4-family conformal formulations (Z4c and CCZ4) via the
! evolve dispatcher. The kernels themselves are checked against exact
! solutions by scripts/test_conformal_exact.py.
!
! :References: Hilditch et al. (2013) PRD 88, 084057; Alic et al. (2012) PRD 85, 064040
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, nr_evolve, evolve_conformal, conformal_layout,
!                awa_initial_data, awa_analytic, nr_options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints
 use evolve_conformal, only: conformal_init_minkowski
 use awa_initial_data, only: awa_init_gauge_wave, awa_prepare_mesh, awa_init_gowdy_expanding
 use awa_analytic, only: awa_gowdy_bssn_gam_dt, awa_gowdy_t0, awa_domain_length, awa_mesh_origin
 use conformal_layout, only: ivar_theta, ivar_Gamx, ivar_Gamy, ivar_Gamz
 use nr_options, only: eps_diss, fd_order, kappa1, kappa2, kappa3, bssn_eta, lapse_gauge, prescribed_lapse
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_z4_all

 private

 character(len=4), parameter :: forms(2) = ['z4c ', 'ccz4']

contains

!-----------------------------------------------------------------------
!+
!  Run the Z4c and CCZ4 tests
!+
!-----------------------------------------------------------------------
subroutine test_z4_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_k1, saved_k2, saved_k3
 integer :: saved_fd, ierr, iform

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_k1 = kappa1
 saved_k2 = kappa2
 saved_k3 = kappa3
 eps_diss = 0._dp
 fd_order = 4
 kappa1 = 0.02_dp
 kappa2 = 0._dp
 kappa3 = 1._dp

 do iform = 1, size(forms)
    write(*,'(/,a,a,a)') '--> testing vacuum ', trim(forms(iform)), ' evolution'
    call set_formulation(trim(forms(iform)), ierr=ierr)
    call test_z4_nvars(trim(forms(iform)), ntests, npass)
    call test_z4_minkowski_stationary(trim(forms(iform)), ntests, npass)
    call test_z4_minkowski_constraints(trim(forms(iform)), ntests, npass)
    call test_z4_gauge_wave_constraints(trim(forms(iform)), ntests, npass)
    call test_z4_gowdy_gam_rhs(trim(forms(iform)), ntests, npass)
    call test_z4_theta_constraint_field(trim(forms(iform)), ntests, npass)
    call test_z4_constraint_damping_decay(trim(forms(iform)), ntests, npass)
 enddo

 eps_diss = saved_eps
 fd_order = saved_fd
 kappa1 = saved_k1
 kappa2 = saved_k2
 kappa3 = saved_k3
 call set_formulation('dummy', ierr=ierr)

end subroutine test_z4_all

!-----------------------------------------------------------------------
!+
!  Z4c and CCZ4 have 22 evolved variables (BSSN plus Theta)
!+
!-----------------------------------------------------------------------
subroutine test_z4_nvars(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)

 call checkval(evolve_nvars(), 22, 0, nfail(1), form//' nvars')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_z4_nvars

!-----------------------------------------------------------------------
!+
!  Minkowski data with Theta = Z = 0 has zero RHS
!+
!-----------------------------------------------------------------------
subroutine test_z4_minkowski_stationary(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_z4_mesh(mesh, u)
 call conformal_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)
 call checkval(maxval(abs(dudt)), 0._dp, 1.d-12, nfail(1), form//' minkowski rhs zero')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_minkowski_stationary

!-----------------------------------------------------------------------
!+
!  Minkowski data satisfies all the constraints
!+
!-----------------------------------------------------------------------
subroutine test_z4_minkowski_constraints(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm
 integer :: nfail(1)

 call make_z4_mesh(mesh, u)
 call conformal_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-12, nfail(1), form//' minkowski constraints')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_minkowski_constraints

!-----------------------------------------------------------------------
!+
!  AwA gauge-wave IC has K_ij != 0: full constraint evaluation at t=0
!+
!-----------------------------------------------------------------------
subroutine test_z4_gauge_wave_constraints(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, dxval, amplitude, kx
 integer :: nfail(1)
 real(dp), parameter :: awa_len = 6.283185307179586_dp

 amplitude = 0.01_dp
 kx = 1._dp
 dxval = awa_len / 32._dp
 call make_z4_mesh(mesh, u, nx=32, dx=dxval)
 call awa_init_gauge_wave(mesh, u, form, t=0._dp, amplitude=amplitude, kx=kx)
 call awa_prepare_mesh(mesh, u, form)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.2d-7, nfail(1), form//' gauge wave constraints small')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_gauge_wave_constraints

!-----------------------------------------------------------------------
!+
!  Gowdy IC: Gamma^i RHS matches analytic d Gamma / dt (Z = 0 on IC)
!+
!-----------------------------------------------------------------------
subroutine test_z4_gowdy_gam_rhs(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dx, x0, x, y, z, err, dtx, dty, dtz, saved_eta, tol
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
 call make_z4_mesh(mesh, u, nx=64, dx=dx, x0=x0, y0=x0, z0=x0)
 call awa_init_gowdy_expanding(mesh, u, form, t=awa_gowdy_t0)
 call awa_prepare_mesh(mesh, u, form)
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
 ! Ghat^i of CCZ4 has the extra 2 gt^ij Z_j, which is only zero up to truncation error
 if (form == 'z4c') then
    tol = 1.76d-5
 else
    tol = 2.38d-5
 endif
 call checkval(err, 0._dp, tol, nfail(1), form//' gowdy gamma rhs')
 call update_test_scores(ntests, nfail, npass)

 bssn_eta = saved_eta
 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed
 deallocate(dudt, u)
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_gowdy_gam_rhs

!-----------------------------------------------------------------------
!+
!  A uniform Theta on Minkowski appears in the constraint norm. For CCZ4
!  K = 0 so only Theta is non-zero; for Z4c the evolved Khat = 0 means
!  K = 2 Theta, which also gives H = (2/3) K^2 = (8/3) Theta^2
!+
!-----------------------------------------------------------------------
subroutine test_z4_theta_constraint_field(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, theta0, ham
 integer :: nfail(1), imin, imax, jmin, jmax, kmin, kmax

 theta0 = 0.05_dp
 call make_z4_mesh(mesh, u)
 call conformal_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u(imin:imax, jmin:jmax, kmin:kmax, ivar_theta) = theta0
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 ham = 0._dp
 if (form == 'z4c') ham = (8._dp / 3._dp) * theta0**2
 call checkval(cnorm, sqrt(theta0**2 + ham**2), 1.d-14, nfail(1), form//' theta constraint field')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_theta_constraint_field

!-----------------------------------------------------------------------
!+
!  Constraint damping drives a uniform Theta perturbation toward zero on
!  Minkowski when kappa1 > 0
!+
!-----------------------------------------------------------------------
subroutine test_z4_constraint_damping_decay(form, ntests, npass)
 character(len=*), intent(in) :: form
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t, dt, theta0, theta_after, decay_ratio, saved_k1, tol
 integer :: nfail(1), step, imin, imax, jmin, jmax, kmin, kmax

 saved_k1 = kappa1
 kappa1 = 1._dp
 theta0 = 0.1_dp
 dt = 0.05_dp

 call make_z4_mesh(mesh, u)
 call conformal_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u(imin:imax, jmin:jmax, kmin:kmax, ivar_theta) = theta0
 allocate(dudt, mold=u)
 t = 0._dp
 do step = 1, 20
    mesh%u = u
    call evolve_rhs(mesh, t, u, dudt)
    u = u + dt * dudt
    t = t + dt
 enddo

 ! forward-Euler decay of a spatially-uniform Theta on Minkowski data is
 ! an ODE integration (all spatial derivatives vanish exactly); Theta
 ! sources K, which weakly feeds back, so the decay is not a pure
 ! exponential but is fully reproducible
 theta_after = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_theta)))
 decay_ratio = theta_after / theta0
 if (form == 'z4c') then
    tol = 0.146_dp
 else
    tol = 0.11_dp
 endif
 call checkval(decay_ratio, 0._dp, tol, nfail(1), form//' theta damping decay')
 call update_test_scores(ntests, nfail, npass)

 kappa1 = saved_k1
 call mesh_cartesian_destroy(mesh)

end subroutine test_z4_constraint_damping_decay

!-----------------------------------------------------------------------
!+
!  Small periodic mesh for the tests
!+
!-----------------------------------------------------------------------
subroutine make_z4_mesh(mesh, u, nx, dx, x0, y0, z0)
 type(cartesian_mesh), intent(out) :: mesh
 real(dp), allocatable, intent(out) :: u(:,:,:,:)
 integer, intent(in), optional :: nx
 real(dp), intent(in), optional :: dx, x0, y0, z0
 integer :: n, nv
 real(dp) :: dxval, xstart, ystart, zstart

 n = 8
 if (present(nx)) n = nx
 dxval = 0.5_dp
 if (present(dx)) dxval = dx
 xstart = 0._dp
 if (present(x0)) xstart = x0
 ystart = 0._dp
 if (present(y0)) ystart = y0
 zstart = 0._dp
 if (present(z0)) zstart = z0
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=n, ny=n, nz=n, nghost=3, nvar=nv, &
      dx=dxval, dy=dxval, dz=dxval, x0=xstart, y0=ystart, z0=zstart)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_z4_mesh

end module test_z4
