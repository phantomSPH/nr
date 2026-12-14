!--------------------------------------------------------------------------!
! NR code — analytic spacetime metrics for geometry kernel tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module metric_analytic
!
! Closed-form 4-metrics and derivatives at a point for unit tests.
! Coordinates: x,y,z Cartesian; mu=0 is time.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, nr_options
!
 use kinds, only: dp
 use nr_options, only: fd_order
 implicit none

 public :: metric_minkowski
 public :: metric_schwarzschild_isotropic
 public :: metric_schwarzschild_isotropic_eps
 public :: metric_schwarzschild_gcov
 public :: metric_schwarzschild_analytic_ders
 public :: metric_brill_lindquist_psi
 public :: metric_brill_lindquist_gcov
 ! Brill-Lindquist head-on parameters used by the BH tests
 real(dp), parameter, public :: bl_m1 = 0.5_dp
 real(dp), parameter, public :: bl_m2 = 0.5_dp
 real(dp), parameter, public :: bl_x1 = -1._dp
 real(dp), parameter, public :: bl_x2 = 1._dp

 private

contains

!----------------------------------------------------------------
!+
!  Brill-Lindquist conformal factor psi = 1 + m1/(2 r1) + m2/(2 r2)
!+
!----------------------------------------------------------------
pure subroutine metric_brill_lindquist_psi(x, y, z, psi, dpsi)
 real(dp), intent(in) :: x, y, z
 real(dp), intent(out) :: psi
 real(dp), intent(out), optional :: dpsi(3)
 real(dp) :: r1, r2, dx1, dx2

 dx1 = x - bl_x1
 dx2 = x - bl_x2
 r1 = sqrt(dx1*dx1 + y*y + z*z)
 r2 = sqrt(dx2*dx2 + y*y + z*z)
 if (r1 < 1.d-12) r1 = 1.d-12
 if (r2 < 1.d-12) r2 = 1.d-12
 psi = 1._dp + 0.5_dp * bl_m1 / r1 + 0.5_dp * bl_m2 / r2
 if (present(dpsi)) then
    dpsi(1) = -0.5_dp * bl_m1 * dx1 / (r1**3) - 0.5_dp * bl_m2 * dx2 / (r2**3)
    dpsi(2) = -0.5_dp * bl_m1 * y / (r1**3) - 0.5_dp * bl_m2 * y / (r2**3)
    dpsi(3) = -0.5_dp * bl_m1 * z / (r1**3) - 0.5_dp * bl_m2 * z / (r2**3)
 endif

end subroutine metric_brill_lindquist_psi

!----------------------------------------------------------------
!+
!  Time-symmetric Brill-Lindquist 4-metric (K_ij = 0, alpha = psi^{-2})
!+
!----------------------------------------------------------------
pure subroutine metric_brill_lindquist_gcov(x, y, z, gcov)
 real(dp), intent(in) :: x, y, z
 real(dp), intent(out) :: gcov(0:3, 0:3)
 real(dp) :: psi, psi4, alpha

 call metric_brill_lindquist_psi(x, y, z, psi)
 psi4 = psi**4
 alpha = 1._dp / (psi * psi)
 gcov = 0._dp
 gcov(0, 0) = -alpha * alpha
 gcov(1, 1) = psi4
 gcov(2, 2) = psi4
 gcov(3, 3) = psi4

end subroutine metric_brill_lindquist_gcov

!----------------------------------------------------------------
!+
!  Radial derivatives of isotropic Schwarzschild g_tt and g_xx; m=2M, M=1
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_radial_ders(r, gtt_r, gtt_rr, gxx_r, gxx_rr)
 real(dp), intent(in) :: r
 real(dp), intent(out) :: gtt_r, gtt_rr, gxx_r, gxx_rr
 real(dp) :: rp1, r2, r3, r4, r5, r6

 if (r <= 0._dp) then
    gtt_r = 0._dp
    gtt_rr = 0._dp
    gxx_r = 0._dp
    gxx_rr = 0._dp
    return
 endif

 rp1 = r + 1._dp
 r2 = r*r
 r3 = r2*r
 r4 = r2*r2
 r5 = r3*r2
 r6 = r3*r3

 ! g_tt = -((r-1)/(r+1))^2  =>  dg_tt/dr = 4*(1-r)/((r+1)^3)
 gtt_r = 4._dp*(1._dp - r) / (r3 + 3._dp*r2 + 3._dp*r + 1._dp)
 gtt_rr = 8._dp*(r - 2._dp) / (r4 + 4._dp*r3 + 6._dp*r2 + 4._dp*r + 1._dp)

 ! g_xx = (1 + 1/r)^4
 gxx_r = -4._dp*rp1**3 / r5
 gxx_rr = rp1*rp1*(8._dp*r + 20._dp) / r6

end subroutine metric_schwarzschild_radial_ders

!----------------------------------------------------------------
!+
!  Analytic dg and d2g for isotropic Schwarzschild at (x,y,z)
!+
!  Metric depends on r only; Cartesian derivatives via chain rule.
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_analytic_ders(x, y, z, dg, d2g)
 real(dp), intent(in) :: x, y, z
 real(dp), intent(out) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(out) :: d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: r, rx, ry, rz, inv_r, inv_r3, gtt_r, gtt_rr, gxx_r, gxx_rr
 real(dp) :: d2f_xx, d2f_yy, d2f_zz, d2f_xy, d2f_xz, d2f_yz
 integer :: d1, d2

 dg = 0._dp
 d2g = 0._dp

 r = sqrt(x*x + y*y + z*z)
 if (r <= 0._dp) return

 inv_r = 1._dp / r
 inv_r3 = inv_r / (r*r)
 rx = x * inv_r
 ry = y * inv_r
 rz = z * inv_r

 call metric_schwarzschild_radial_ders(r, gtt_r, gtt_rr, gxx_r, gxx_rr)

 ! g_tt(r): first derivatives (dir 1=x, 2=y, 3=z)
 dg(0, 0, 1) = gtt_r * rx
 dg(0, 0, 2) = gtt_r * ry
 dg(0, 0, 3) = gtt_r * rz

 ! g_xx = g_yy = g_zz
 dg(1, 1, 1) = gxx_r * rx
 dg(1, 1, 2) = gxx_r * ry
 dg(1, 1, 3) = gxx_r * rz
 dg(2, 2, 1) = dg(1, 1, 1)
 dg(2, 2, 2) = dg(1, 1, 2)
 dg(2, 2, 3) = dg(1, 1, 3)
 dg(3, 3, 1) = dg(1, 1, 1)
 dg(3, 3, 2) = dg(1, 1, 2)
 dg(3, 3, 3) = dg(1, 1, 3)

 ! second derivatives: f(r) with f' and f''
 d2f_xx = gtt_rr*rx*rx + gtt_r*(inv_r - x*x*inv_r3)
 d2f_yy = gtt_rr*ry*ry + gtt_r*(inv_r - y*y*inv_r3)
 d2f_zz = gtt_rr*rz*rz + gtt_r*(inv_r - z*z*inv_r3)
 d2f_xy = gtt_rr*rx*ry - gtt_r*x*y*inv_r3
 d2f_xz = gtt_rr*rx*rz - gtt_r*x*z*inv_r3
 d2f_yz = gtt_rr*ry*rz - gtt_r*y*z*inv_r3

 d2g(0, 0, 1, 1) = d2f_xx
 d2g(0, 0, 2, 2) = d2f_yy
 d2g(0, 0, 3, 3) = d2f_zz
 d2g(0, 0, 1, 2) = d2f_xy
 d2g(0, 0, 2, 1) = d2f_xy
 d2g(0, 0, 1, 3) = d2f_xz
 d2g(0, 0, 3, 1) = d2f_xz
 d2g(0, 0, 2, 3) = d2f_yz
 d2g(0, 0, 3, 2) = d2f_yz

 d2f_xx = gxx_rr*rx*rx + gxx_r*(inv_r - x*x*inv_r3)
 d2f_yy = gxx_rr*ry*ry + gxx_r*(inv_r - y*y*inv_r3)
 d2f_zz = gxx_rr*rz*rz + gxx_r*(inv_r - z*z*inv_r3)
 d2f_xy = gxx_rr*rx*ry - gxx_r*x*y*inv_r3
 d2f_xz = gxx_rr*rx*rz - gxx_r*x*z*inv_r3
 d2f_yz = gxx_rr*ry*rz - gxx_r*y*z*inv_r3

 d2g(1, 1, 1, 1) = d2f_xx
 d2g(1, 1, 2, 2) = d2f_yy
 d2g(1, 1, 3, 3) = d2f_zz
 d2g(1, 1, 1, 2) = d2f_xy
 d2g(1, 1, 2, 1) = d2f_xy
 d2g(1, 1, 1, 3) = d2f_xz
 d2g(1, 1, 3, 1) = d2f_xz
 d2g(1, 1, 2, 3) = d2f_yz
 d2g(1, 1, 3, 2) = d2f_yz

 do d2 = 0, 3
    do d1 = 0, 3
       d2g(2, 2, d1, d2) = d2g(1, 1, d1, d2)
       d2g(3, 3, d1, d2) = d2g(1, 1, d1, d2)
    enddo
 enddo

end subroutine metric_schwarzschild_analytic_ders

!----------------------------------------------------------------
!+
!  Minkowski metric and vanishing derivatives at any point
!+
!----------------------------------------------------------------
subroutine metric_minkowski(gcov, dg, d2g)
 real(dp), intent(out) :: gcov(0:3, 0:3)
 real(dp), intent(out) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(out) :: d2g(0:3, 0:3, 0:3, 0:3)

 gcov = 0._dp
 gcov(0, 0) = -1._dp
 gcov(1, 1) = 1._dp
 gcov(2, 2) = 1._dp
 gcov(3, 3) = 1._dp
 dg = 0._dp
 d2g = 0._dp

end subroutine metric_minkowski

!----------------------------------------------------------------
!+
!  Isotropic Schwarzschild metric and FD derivatives at (x,y,z)
!+
!  Mass parameter M=1, m=2M.  Avoid the origin (r=0).
!  Default FD spacing eps = 1.d-4; order-4 stencils matching fd_operators.
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_isotropic(x, y, z, gcov, dg, d2g)
 real(dp), intent(in) :: x, y, z
 real(dp), intent(out) :: gcov(0:3, 0:3)
 real(dp), intent(out) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(out) :: d2g(0:3, 0:3, 0:3, 0:3)
 real(dp), parameter :: eps_default = 1.d-4

 call metric_schwarzschild_isotropic_eps(x, y, z, eps_default, gcov, dg, d2g)

end subroutine metric_schwarzschild_isotropic

!----------------------------------------------------------------
!+
!  Isotropic Schwarzschild with caller-specified FD spacing eps
!+
!  fd_order matches module nr_options / fd_operators (2 or 4, default nr_options%fd_order).
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_isotropic_eps(x, y, z, eps, gcov, dg, d2g, fd_order)
 real(dp), intent(in) :: x, y, z, eps
 real(dp), intent(out) :: gcov(0:3, 0:3)
 real(dp), intent(out) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(out) :: d2g(0:3, 0:3, 0:3, 0:3)
 integer, intent(in), optional :: fd_order
 integer :: nord

 nord = metric_fd_order(fd_order)
 call metric_schwarzschild_gcov(x, y, z, gcov)
 call metric_schwarzschild_fd(x, y, z, gcov, dg, d2g, eps, nord)

end subroutine metric_schwarzschild_isotropic_eps

!----------------------------------------------------------------
!+
!  Isotropic Schwarzschild gcov at (x,y,z); M=1, m=2M
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_gcov(x, y, z, gcov)
 real(dp), intent(in) :: x, y, z
 real(dp), intent(out) :: gcov(0:3, 0:3)
 real(dp) :: r, psi, psi4, gtt, gxx
 real(dp), parameter :: m = 2._dp

 gcov = 0._dp
 r = sqrt(x*x + y*y + z*z)
 if (r <= 0._dp) return

 psi = 1._dp + 0.5_dp * m / r
 psi4 = psi**4
 gtt = -((1._dp - 0.5_dp*m/r) / psi)**2
 gxx = psi4

 gcov(0, 0) = gtt
 gcov(1, 1) = gxx
 gcov(2, 2) = gxx
 gcov(3, 3) = gxx

end subroutine metric_schwarzschild_gcov

!----------------------------------------------------------------
!+
!  Resolve FD order for metric stencils (2 or 4; default from nr_options%fd_order)
!+
!----------------------------------------------------------------
integer function metric_fd_order(order)
 integer, intent(in), optional :: order

 if (present(order)) then
    metric_fd_order = order
 else
    metric_fd_order = fd_order
 endif
 if (metric_fd_order /= 2 .and. metric_fd_order /= 4) metric_fd_order = 4

end function metric_fd_order

!----------------------------------------------------------------
!+
!  Centred first derivative along one axis (matches fd_operators)
!+
!----------------------------------------------------------------
subroutine metric_fd_d1(fm2, fm1, f0, fp1, fp2, h, order, df)
 real(dp), intent(in) :: fm2, fm1, f0, fp1, fp2, h
 integer, intent(in) :: order
 real(dp), intent(out) :: df

 if (order == 2) then
    df = (fp1 - fm1) / (2._dp*h)
 else
    df = (-fp2 + 8._dp*fp1 - 8._dp*fm1 + fm2) / (12._dp*h)
 endif

end subroutine metric_fd_d1

!----------------------------------------------------------------
!+
!  Centred second derivative along one axis (matches fd_operators)
!+
!----------------------------------------------------------------
subroutine metric_fd_d2(fm2, fm1, f0, fp1, fp2, h, order, d2f)
 real(dp), intent(in) :: fm2, fm1, f0, fp1, fp2, h
 integer, intent(in) :: order
 real(dp), intent(out) :: d2f
 real(dp) :: h2

 h2 = h*h
 if (order == 2) then
    d2f = (fp1 - 2._dp*f0 + fm1) / h2
 else
    d2f = (-fp2 + 16._dp*fp1 - 30._dp*f0 + 16._dp*fm1 - fm2) / (12._dp*h2)
 endif

end subroutine metric_fd_d2

!----------------------------------------------------------------
!+
!  dg(:,:,ax) at (x,y,z) by differentiating gcov along axis ax
!+
!  ax = 1,2,3 for x,y,z; stencils match fd_operators at the same order.
!+
!----------------------------------------------------------------
subroutine metric_dg_axis_at(x, y, z, ax, h, order, dg_ax)
 real(dp), intent(in) :: x, y, z, h
 integer, intent(in) :: ax, order
 real(dp), intent(out) :: dg_ax(0:3, 0:3)
 real(dp) :: gc(0:3, 0:3), gp(0:3, 0:3), gm(0:3, 0:3), gpp(0:3, 0:3), gmm(0:3, 0:3)
 integer :: mu, nu

 call metric_schwarzschild_gcov(x, y, z, gc)
 if (order == 2) then
    if (ax == 1) then
       call metric_schwarzschild_gcov(x + h, y, z, gp)
       call metric_schwarzschild_gcov(x - h, y, z, gm)
    elseif (ax == 2) then
       call metric_schwarzschild_gcov(x, y + h, z, gp)
       call metric_schwarzschild_gcov(x, y - h, z, gm)
    else
       call metric_schwarzschild_gcov(x, y, z + h, gp)
       call metric_schwarzschild_gcov(x, y, z - h, gm)
    endif
    do nu = 0, 3
       do mu = 0, 3
          call metric_fd_d1(gm(mu, nu), gm(mu, nu), gc(mu, nu), gp(mu, nu), gp(mu, nu), &
               h, order, dg_ax(mu, nu))
       enddo
    enddo
 else
    if (ax == 1) then
       call metric_schwarzschild_gcov(x + h, y, z, gp)
       call metric_schwarzschild_gcov(x - h, y, z, gm)
       call metric_schwarzschild_gcov(x + 2._dp*h, y, z, gpp)
       call metric_schwarzschild_gcov(x - 2._dp*h, y, z, gmm)
    elseif (ax == 2) then
       call metric_schwarzschild_gcov(x, y + h, z, gp)
       call metric_schwarzschild_gcov(x, y - h, z, gm)
       call metric_schwarzschild_gcov(x, y + 2._dp*h, z, gpp)
       call metric_schwarzschild_gcov(x, y - 2._dp*h, z, gmm)
    else
       call metric_schwarzschild_gcov(x, y, z + h, gp)
       call metric_schwarzschild_gcov(x, y, z - h, gm)
       call metric_schwarzschild_gcov(x, y, z + 2._dp*h, gpp)
       call metric_schwarzschild_gcov(x, y, z - 2._dp*h, gmm)
    endif
    do nu = 0, 3
       do mu = 0, 3
          call metric_fd_d1(gmm(mu, nu), gm(mu, nu), gc(mu, nu), gp(mu, nu), gpp(mu, nu), &
               h, order, dg_ax(mu, nu))
       enddo
    enddo
 endif

end subroutine metric_dg_axis_at

!----------------------------------------------------------------
!+
!  Mixed partial d2g(:,:,ax1,ax2) via same-order sequential FD
!+
!  e.g. d2/dxdy = d/dy (dg/dx), each derivative at the chosen order.
!+
!----------------------------------------------------------------
subroutine metric_d2g_cross_at(x, y, z, ax1, ax2, h, order, d2g_cross)
 real(dp), intent(in) :: x, y, z, h
 integer, intent(in) :: ax1, ax2, order
 real(dp), intent(out) :: d2g_cross(0:3, 0:3)
 real(dp) :: slice_m2(0:3, 0:3), slice_m1(0:3, 0:3), slice_0(0:3, 0:3)
 real(dp) :: slice_p1(0:3, 0:3), slice_p2(0:3, 0:3)
 real(dp) :: xx, yy, zz, d2f
 integer :: mu, nu

 xx = x
 yy = y
 zz = z

 if (ax2 == 1) then
    call metric_dg_axis_at(xx - 2._dp*h, yy, zz, ax1, h, order, slice_m2)
    call metric_dg_axis_at(xx - h, yy, zz, ax1, h, order, slice_m1)
    call metric_dg_axis_at(xx, yy, zz, ax1, h, order, slice_0)
    call metric_dg_axis_at(xx + h, yy, zz, ax1, h, order, slice_p1)
    call metric_dg_axis_at(xx + 2._dp*h, yy, zz, ax1, h, order, slice_p2)
 elseif (ax2 == 2) then
    call metric_dg_axis_at(xx, yy - 2._dp*h, zz, ax1, h, order, slice_m2)
    call metric_dg_axis_at(xx, yy - h, zz, ax1, h, order, slice_m1)
    call metric_dg_axis_at(xx, yy, zz, ax1, h, order, slice_0)
    call metric_dg_axis_at(xx, yy + h, zz, ax1, h, order, slice_p1)
    call metric_dg_axis_at(xx, yy + 2._dp*h, zz, ax1, h, order, slice_p2)
 else
    call metric_dg_axis_at(xx, yy, zz - 2._dp*h, ax1, h, order, slice_m2)
    call metric_dg_axis_at(xx, yy, zz - h, ax1, h, order, slice_m1)
    call metric_dg_axis_at(xx, yy, zz, ax1, h, order, slice_0)
    call metric_dg_axis_at(xx, yy, zz + h, ax1, h, order, slice_p1)
    call metric_dg_axis_at(xx, yy, zz + 2._dp*h, ax1, h, order, slice_p2)
 endif

 do nu = 0, 3
    do mu = 0, 3
       if (order == 2) then
          call metric_fd_d1(slice_m1(mu, nu), slice_m1(mu, nu), slice_0(mu, nu), &
               slice_p1(mu, nu), slice_p1(mu, nu), h, order, d2f)
       else
          call metric_fd_d1(slice_m2(mu, nu), slice_m1(mu, nu), slice_0(mu, nu), &
               slice_p1(mu, nu), slice_p2(mu, nu), h, order, d2f)
       endif
       d2g_cross(mu, nu) = d2f
    enddo
 enddo

end subroutine metric_d2g_cross_at

!----------------------------------------------------------------
!+
!  Centred finite-difference dg and d2g from metric_schwarzschild_gcov
!+
!  All stencils at a single order (2 or 4), matching fd_operators.
!+
!----------------------------------------------------------------
subroutine metric_schwarzschild_fd(x, y, z, gcov, dg, d2g, eps, order)
 real(dp), intent(in) :: x, y, z, eps
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(dp), intent(out) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(out) :: d2g(0:3, 0:3, 0:3, 0:3)
 integer, intent(in) :: order
 real(dp) :: gplus(0:3, 0:3), gminus(0:3, 0:3)
 real(dp) :: gpp(0:3, 0:3), gmm(0:3, 0:3), d2g_xy(0:3, 0:3)
 integer :: mu, nu, dir

 dg = 0._dp
 d2g = 0._dp

 do dir = 1, 3
    call metric_dg_axis_at(x, y, z, dir, eps, order, dg(:, :, dir))

    if (order == 2) then
       if (dir == 1) then
          call metric_schwarzschild_gcov(x + eps, y, z, gplus)
          call metric_schwarzschild_gcov(x - eps, y, z, gminus)
       elseif (dir == 2) then
          call metric_schwarzschild_gcov(x, y + eps, z, gplus)
          call metric_schwarzschild_gcov(x, y - eps, z, gminus)
       else
          call metric_schwarzschild_gcov(x, y, z + eps, gplus)
          call metric_schwarzschild_gcov(x, y, z - eps, gminus)
       endif
       do nu = 0, 3
          do mu = 0, 3
             call metric_fd_d2(gminus(mu, nu), gminus(mu, nu), gcov(mu, nu), &
                  gplus(mu, nu), gplus(mu, nu), eps, order, d2g(mu, nu, dir, dir))
          enddo
       enddo
    else
       if (dir == 1) then
          call metric_schwarzschild_gcov(x + eps, y, z, gplus)
          call metric_schwarzschild_gcov(x - eps, y, z, gminus)
          call metric_schwarzschild_gcov(x + 2._dp*eps, y, z, gpp)
          call metric_schwarzschild_gcov(x - 2._dp*eps, y, z, gmm)
       elseif (dir == 2) then
          call metric_schwarzschild_gcov(x, y + eps, z, gplus)
          call metric_schwarzschild_gcov(x, y - eps, z, gminus)
          call metric_schwarzschild_gcov(x, y + 2._dp*eps, z, gpp)
          call metric_schwarzschild_gcov(x, y - 2._dp*eps, z, gmm)
       else
          call metric_schwarzschild_gcov(x, y, z + eps, gplus)
          call metric_schwarzschild_gcov(x, y, z - eps, gminus)
          call metric_schwarzschild_gcov(x, y, z + 2._dp*eps, gpp)
          call metric_schwarzschild_gcov(x, y, z - 2._dp*eps, gmm)
       endif
       do nu = 0, 3
          do mu = 0, 3
             call metric_fd_d2(gmm(mu, nu), gminus(mu, nu), gcov(mu, nu), gplus(mu, nu), &
                  gpp(mu, nu), eps, order, d2g(mu, nu, dir, dir))
          enddo
       enddo
    endif
 enddo

 call metric_d2g_cross_at(x, y, z, 1, 2, eps, order, d2g_xy)
 d2g(:, :, 1, 2) = d2g_xy
 d2g(:, :, 2, 1) = d2g_xy

 call metric_d2g_cross_at(x, y, z, 1, 3, eps, order, d2g_xy)
 d2g(:, :, 1, 3) = d2g_xy
 d2g(:, :, 3, 1) = d2g_xy

 call metric_d2g_cross_at(x, y, z, 2, 3, eps, order, d2g_xy)
 d2g(:, :, 2, 3) = d2g_xy
 d2g(:, :, 3, 2) = d2g_xy

end subroutine metric_schwarzschild_fd

end module metric_analytic
