!--------------------------------------------------------------------------!
! NR code — vacuum CCZ4 evolution tests
!--------------------------------------------------------------------------!
module test_ccz4
!
! Tests for the chi-BSSN-like CCZ4 backend via the evolve dispatcher.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, nr_evolve, evolve_ccz4, ccz4_layout, nr_options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints
 use evolve_ccz4, only: evolve_ccz4_init_minkowski
 use awa_initial_data, only: awa_init_gauge_wave, awa_prepare_mesh, awa_init_gowdy_expanding
 use awa_analytic, only: awa_gowdy_bssn_gam_dt, awa_gowdy_t0, awa_domain_length, awa_mesh_origin
 use ccz4_layout, only: ccz4_nvar, ivar_theta, ivar_Zx, ivar_Zy, ivar_Zz, ivar_Gamx, ivar_Gamy, ivar_Gamz
 use nr_options, only: eps_diss, fd_order, kappa1, kappa2, bssn_eta, lapse_gauge, prescribed_lapse
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_ccz4_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all CCZ4 tests
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_k1, saved_k2
 integer :: saved_fd, ierr

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_k1 = kappa1
 saved_k2 = kappa2
 eps_diss = 0._dp
 fd_order = 4
 kappa1 = 0.02_dp
 kappa2 = 0._dp

 write(*,'(/,a)') '--> testing vacuum CCZ4 evolution'

 call set_formulation('ccz4', ierr=ierr)
 call test_ccz4_nvars(ntests, npass)
 call test_ccz4_minkowski_stationary(ntests, npass)
 call test_ccz4_minkowski_constraints(ntests, npass)
 call test_ccz4_gauge_wave_constraints(ntests, npass)
 call test_ccz4_gowdy_gam_rhs(ntests, npass)
 call test_ccz4_theta_constraint_field(ntests, npass)
 call test_ccz4_constraint_damping_decay(ntests, npass)

 eps_diss = saved_eps
 fd_order = saved_fd
 kappa1 = saved_k1
 kappa2 = saved_k2
 call set_formulation('dummy', ierr=ierr)

end subroutine test_ccz4_all

!-----------------------------------------------------------------------
!+
!  CCZ4 has 25 evolved variables
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_nvars(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nv

 nv = evolve_nvars()
 call checkval(real(nv, kind=dp), real(ccz4_nvar, kind=dp), 0._dp, nfail(1), 'ccz4 nvars')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_ccz4_nvars

!-----------------------------------------------------------------------
!+
!  Minkowski data with Theta=Z=0 has zero RHS
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_minkowski_stationary(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_ccz4_mesh(mesh, u)
 call evolve_ccz4_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)
 call checkval(maxval(abs(dudt)), 0._dp, 1.d-12, nfail(1), 'ccz4 minkowski rhs zero')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_minkowski_stationary

!-----------------------------------------------------------------------
!+
!  Minkowski data satisfies the CCZ4 Hamiltonian and momentum constraints
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_minkowski_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm
 integer :: nfail(1)

 call make_ccz4_mesh(mesh, u)
 call evolve_ccz4_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-12, nfail(1), 'ccz4 minkowski constraints')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_minkowski_constraints

!-----------------------------------------------------------------------
!+
!  AwA gauge-wave IC has K_ij != 0: full constraint evaluation at t=0
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_gauge_wave_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, dxval, amplitude, kx
 integer :: nfail(1)
 real(dp), parameter :: awa_len = 6.283185307179586_dp

 amplitude = 0.01_dp
 kx = 1._dp
 dxval = awa_len / 32._dp
 call make_ccz4_mesh(mesh, u, nx=32, dx=dxval)
 call awa_init_gauge_wave(mesh, u, 'ccz4', t=0._dp, amplitude=amplitude, kx=kx)
 call awa_prepare_mesh(mesh, u, 'ccz4')
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.7d-7, nfail(1), 'ccz4 gauge wave constraints small')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_gauge_wave_constraints

!-----------------------------------------------------------------------
!+
!  Gowdy IC: CCZ4 Gamma^i RHS matches analytic d Gamma / dt (Z = 0 on IC)
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_gowdy_gam_rhs(ntests, npass)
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
 call make_ccz4_mesh(mesh, u, nx=64, dx=dx, x0=x0, y0=x0, z0=x0)
 call awa_init_gowdy_expanding(mesh, u, 'ccz4', t=awa_gowdy_t0)
 call awa_prepare_mesh(mesh, u, 'ccz4')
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
 call checkval(err, 0._dp, 2.1d-5, nfail(1), 'ccz4 gowdy gamma rhs')
 call update_test_scores(ntests, nfail, npass)

 bssn_eta = saved_eta
 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed
 deallocate(dudt, u)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_gowdy_gam_rhs

!-----------------------------------------------------------------------
!+
!  A uniform Theta perturbation on Minkowski enters H_ccz4 = H_bssn + 2*Theta
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_theta_constraint_field(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, theta0
 integer :: nfail(1), i, j, k, imin, imax, jmin, jmax, kmin, kmax

 theta0 = 0.05_dp
 call make_ccz4_mesh(mesh, u)
 call evolve_ccz4_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ivar_theta) = theta0
       enddo
    enddo
 enddo
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 2._dp * theta0, 1.d-12, nfail(1), 'ccz4 theta constraint field')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_theta_constraint_field

!-----------------------------------------------------------------------
!+
!  Constraint damping drives a uniform Theta perturbation toward zero on
!  Minkowski (H=0) when kappa1 > 0
!+
!-----------------------------------------------------------------------
subroutine test_ccz4_constraint_damping_decay(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:), u0(:,:,:,:)
 real(dp) :: t, dt, theta0, theta_after, decay_ratio
 integer :: nfail(1), step, i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: saved_k1

 saved_k1 = kappa1
 kappa1 = 1._dp
 theta0 = 0.1_dp
 dt = 0.05_dp

 call make_ccz4_mesh(mesh, u)
 call evolve_ccz4_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ivar_theta) = theta0
          u(i, j, k, ivar_Zx) = 0._dp
          u(i, j, k, ivar_Zy) = 0._dp
          u(i, j, k, ivar_Zz) = 0._dp
       enddo
    enddo
 enddo
 allocate(u0, mold=u)
 u0 = u
 allocate(dudt, mold=u)
 t = 0._dp
 do step = 1, 20
    mesh%u = u
    call evolve_rhs(mesh, t, u, dudt)
    u = u + dt * dudt
    t = t + dt
 enddo

 theta_after = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_theta)))
 ! forward-Euler decay of a spatially-uniform Theta on exact Minkowski data
 ! is a deterministic ODE integration (no FD truncation error possible since
 ! all spatial derivatives of constant fields vanish exactly); Theta sources
 ! K via the CCZ4 coupling above, which weakly feeds back into H, so the
 ! decay is not a pure exponential but is still fully reproducible
 decay_ratio = theta_after / theta0
 call checkval(decay_ratio, 0._dp, 0.17_dp, nfail(1), 'ccz4 theta damping decay')
 call update_test_scores(ntests, nfail, npass)

 kappa1 = saved_k1
 call mesh_cartesian_destroy(mesh)

end subroutine test_ccz4_constraint_damping_decay

!-----------------------------------------------------------------------
!+
!  Small periodic mesh for CCZ4 tests
!+
!-----------------------------------------------------------------------
subroutine make_ccz4_mesh(mesh, u, nx, dx, x0, y0, z0)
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

end subroutine make_ccz4_mesh

end module test_ccz4
