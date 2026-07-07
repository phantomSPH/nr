!--------------------------------------------------------------------------!
! NR code — geometry kernel and Fortran/C layout tests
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
! :Dependencies: kinds, geom_c, geom_layout, metric_analytic, testutils
!
 use kinds, only: dp
 use geom_c, only: geom_inverse_metric, geom_christoffel, geom_ricci, &
      geom_ricci_scalar, geom_layout_mark
 use metric_analytic, only: metric_minkowski, metric_schwarzschild_isotropic, &
      metric_schwarzschild_isotropic_eps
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

 call checkval(abs(r_scalar), 0._dp, 1.d-7, nfail(1), 'schwarzschild ricci scalar')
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
 call checkval(err_fine, 0._dp, 1.d-10, nfail(1), 'schwarzschild ricci fd eps fine')
 call checkval(ratio, expect_ratio, 8.d-2, nfail(2), &
      'schwarzschild ricci halves eps sixteenths err')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_geom_schwarzschild_ricci_convergence

end module test_geometry
