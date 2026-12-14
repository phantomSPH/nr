!--------------------------------------------------------------------------!
! NR code — geometry kernel and Fortran/C layout tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_geometry
!
! Unit tests for SymPy-generated geometry C kernels via geom_c.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, geom_c, geom_layout, metric_analytic, mesh_cartesian, fd_operators, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use fd_operators, only: fd_ddx, fd_d2dx2
 use geom_c, only: geom_inverse_metric, geom_christoffel, geom_ricci, &
      geom_ricci_scalar, geom_layout_mark
 use metric_analytic, only: metric_minkowski, metric_schwarzschild_isotropic, &
      metric_schwarzschild_isotropic_eps, metric_schwarzschild_gcov
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_geometry_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all geometry / codegen binding tests
!+
!-----------------------------------------------------------------------
subroutine test_geometry_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing geometry C kernels and Fortran/C layout'

 call test_geom_layout_mark(ntests, npass)
 call test_geom_minkowski_inverse(ntests, npass)
 call test_geom_minkowski_christoffel(ntests, npass)
 call test_geom_minkowski_ricci(ntests, npass)
 call test_geom_schwarzschild_ricci(ntests, npass)
 call test_geom_schwarzschild_ricci_convergence(ntests, npass)
 call test_geom_metric_fd_operator_agreement(ntests, npass)

end subroutine test_geometry_all

!-----------------------------------------------------------------------
!+
!  Layout helper marks gcov with mu + 10*nu (+ offset)
!+
!-----------------------------------------------------------------------
subroutine test_geom_layout_mark(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), mu, nu
 real(dp) :: gcov(0:3, 0:3), expected, err

 gcov = 0._dp
 call geom_layout_mark(gcov, 1._dp)

 err = 0._dp
 do nu = 0, 3
    do mu = 0, 3
       expected = 1._dp + real(mu, dp) + 10._dp*real(nu, dp)
       err = max(err, abs(gcov(mu, nu) - expected))
    enddo
 enddo

 call checkval(err, 0._dp, 1.d-14, nfail(1), 'geom layout mark')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_layout_mark

!-----------------------------------------------------------------------
!+
!  Minkowski inverse metric matches the flat metric
!+
!-----------------------------------------------------------------------
subroutine test_geom_minkowski_inverse(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), mu, nu
 real(dp) :: gcov(0:3, 0:3), gcon(0:3, 0:3), dg(0:3, 0:3, 0:3)
 real(dp) :: d2g(0:3, 0:3, 0:3, 0:3), err

 call metric_minkowski(gcov, dg, d2g)
 call geom_inverse_metric(gcov, gcon)

 err = 0._dp
 do nu = 0, 3
    do mu = 0, 3
       err = max(err, abs(gcon(mu, nu) - gcov(mu, nu)))
    enddo
 enddo

 call checkval(err, 0._dp, 1.d-12, nfail(1), 'minkowski inverse metric')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_minkowski_inverse

!-----------------------------------------------------------------------
!+
!  Minkowski Christoffel symbols vanish
!+
!-----------------------------------------------------------------------
subroutine test_geom_minkowski_christoffel(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: gcov(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: gamma(0:3, 0:3, 0:3), err

 call metric_minkowski(gcov, dg, d2g)
 call geom_christoffel(gcov, dg, gamma)

 err = maxval(abs(gamma))
 call checkval(err, 0._dp, 1.d-12, nfail(1), 'minkowski christoffel')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_minkowski_christoffel

!-----------------------------------------------------------------------
!+
!  Minkowski Ricci tensor and scalar vanish
!+
!-----------------------------------------------------------------------
subroutine test_geom_minkowski_ricci(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(2)
 real(dp) :: gcov(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: ricci(0:3, 0:3), r_scalar, err

 call metric_minkowski(gcov, dg, d2g)
 call geom_ricci(gcov, dg, d2g, ricci)
 r_scalar = geom_ricci_scalar(gcov, dg, d2g)

 err = maxval(abs(ricci))
 call checkval(err, 0._dp, 1.d-10, nfail(1), 'minkowski ricci tensor')
 call checkval(abs(r_scalar), 0._dp, 1.d-10, nfail(2), 'minkowski ricci scalar')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_minkowski_ricci

!-----------------------------------------------------------------------
!+
!  Vacuum Schwarzschild Ricci scalar is near zero away from the origin
!+
!-----------------------------------------------------------------------
subroutine test_geom_schwarzschild_ricci(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: gcov(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: r_scalar

 call metric_schwarzschild_isotropic(4._dp, 0._dp, 0._dp, gcov, dg, d2g)
 r_scalar = geom_ricci_scalar(gcov, dg, d2g)

 call checkval(abs(r_scalar), 0._dp, 5.2d-8, nfail(1), 'schwarzschild ricci scalar')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_schwarzschild_ricci

!-----------------------------------------------------------------------
!+
!  Halving FD eps reduces |R| by ~16 (4th-order stencils, fd_operators)
!+
!  All metric FD at order 4.  At (4,0,0) with eps_coarse = 1.8d-2 and
!  eps_fine = 9.d-3 the observed error ratio is ~15.
!+
!-----------------------------------------------------------------------
subroutine test_geom_schwarzschild_ricci_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(2)
 real(dp) :: gcov(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: err_coarse, err_fine, ratio, r_scalar
 real(dp), parameter :: x = 4._dp, y = 0._dp, z = 0._dp
 real(dp), parameter :: eps_coarse = 1.8d-2
 real(dp), parameter :: eps_fine = 9.d-3
 real(dp), parameter :: expect_ratio = 16._dp

 call metric_schwarzschild_isotropic_eps(x, y, z, eps_coarse, gcov, dg, d2g, fd_order=4)
 err_coarse = abs(geom_ricci_scalar(gcov, dg, d2g))

 call metric_schwarzschild_isotropic_eps(x, y, z, eps_fine, gcov, dg, d2g, fd_order=4)
 r_scalar = geom_ricci_scalar(gcov, dg, d2g)
 err_fine = abs(r_scalar)

 if (err_fine > 0._dp) then
    ratio = err_coarse / err_fine
 else
    ratio = 0._dp
 endif

 ! observed |R| ~ 5.9e-12 at eps_fine; ratio ~ 15.0 (rel err vs 16 ~ 6e-2)
 call checkval(err_fine, 0._dp, 7.0d-12, nfail(1), 'schwarzschild ricci fd eps fine')
 call checkval(ratio, expect_ratio, 7.5d-2, nfail(2), &
      'schwarzschild ricci halves eps sixteenths err')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_schwarzschild_ricci_convergence

!-----------------------------------------------------------------------
!+
!  metric_analytic FD stencils agree with fd_operators at orders 2 and 4
!+
!  Tabulates g_xx on a mesh, compares d/dx and d2/dx2 at (4,0,0) with
!  pointwise metric FD at the same order.
!+
!-----------------------------------------------------------------------
subroutine test_geom_metric_fd_operator_agreement(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 integer :: nfail(1), nord, i, j, k, ic, jc, kc, nghost
 real(dp) :: dx, x, y, z, gcov(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp), allocatable :: d1(:,:,:), d2(:,:,:)
 real(dp), parameter :: x0 = 0.25_dp, y0 = 0._dp, z0 = 0._dp
 real(dp), parameter :: xc = 4._dp, yc = 0._dp, zc = 0._dp
 integer, parameter :: nx = 32, ny = 8, nz = 8

 do nord = 2, 4, 2
    nghost = 2
    if (nord == 4) nghost = 3
    dx = 0.25_dp
    ic = 16
    jc = 1
    kc = 1

    call mesh_cartesian_init(mesh, nx=nx, ny=ny, nz=nz, nghost=nghost, nvar=1, &
         dx=dx, dy=dx, dz=dx, x0=x0, y0=y0, z0=z0, &
         bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
    call mesh%allocate_fields()

    do k = 1, mesh%nz
       do j = 1, mesh%ny
          do i = 1, mesh%nx
             call mesh%coord(i, j, k, x, y, z)
             call metric_schwarzschild_gcov(x, y, z, gcov)
             mesh%u(i, j, k, 1) = gcov(1, 1)
          enddo
       enddo
    enddo
    call mesh%fill_ghosts()

    call fd_ddx(mesh, 1, d1, order=nord)
    call fd_d2dx2(mesh, 1, d2, order=nord)

    call metric_schwarzschild_isotropic_eps(xc, yc, zc, dx, gcov, dg, d2g, fd_order=nord)

    call checkval(abs(d1(ic, jc, kc) - dg(1, 1, 1)), 0._dp, 1.d-10, nfail(1), &
         'metric fd d/dx matches fd_operators')
    call update_test_scores(ntests, nfail, npass)
    call checkval(abs(d2(ic, jc, kc) - d2g(1, 1, 1, 1)), 0._dp, 1.d-8, nfail(1), &
         'metric fd d2/dx2 matches fd_operators')
    call update_test_scores(ntests, nfail, npass)

    call mesh_cartesian_destroy(mesh)
 enddo

end subroutine test_geom_metric_fd_operator_agreement

end module test_geometry
