!--------------------------------------------------------------------------!
! NR code — analytic short-range momentum field of a hole
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module puncture_fields
!
! Analytic singular fields of a hole, for the two representations of
! notes D7. A wormhole has the conformal factor alpha/2r, of which the
! short-range part alpha erfc(r/sqrt(2) s)/2r is analytic. A trumpet has
! the conformal factor of the maximal trumpet slice of Schwarzschild,
! Psi_tr(r), cut off smoothly between r1 = s and r2 = 5 s, and the
! momentum X_tr = 2 kappa (3 n n - delta)/r^3 with kappa = C/32 pi,
! C = 3 sqrt(3) m^2/4: the trace-free extrinsic curvature of that slice.
!
! The momentum of a hole enters through a tensor X^ij = Psi^4 pi^ij whose
! singular part at the hole is the Bowen-York tensor. Here that part is
! given compact support: X = L V is the flat conformal Killing form of
!
!   V^i = [8 p^i A(r) - p^j d_i d_j B(r)] / (64 pi),
!   A = erfc(r/sqrt(2) s)/r ,  B = r erfc(r/sqrt(2) s),
!
! which is the Bowen-York vector potential (A = 1/r, B = r) near the hole
! and vanishes beyond a few s. Its divergence is
!
!   d_j X^ij = -p^i delta(x)/2 + rho^i ,
!   rho^i = [32 pi p^i G(r) + p^j d_i d_j kappa(r)] / (64 pi),
!
! with G the normalised Gaussian of width s and kappa = (8/3) A
! - (4/3) Laplacian(B), a smooth function: the rest of the momentum field
! is the response of the mesh to the smooth source -rho.
!
! All the radial functions are sums of powers of r times erfc(r/sqrt(2) s)
! or times the Gaussian g = sqrt(2/pi) exp(-r^2/2 s^2)/s. Such sums are
! closed under D = (1/r) d/dr, and the Cartesian derivatives of a radial
! function follow from its D-derivatives, so derivatives of any order are
! generated rather than written out.
!
! The trumpet momentum is treated the same way, as X = L V with
! V^i = kappa d_i A(r): it equals X_tr plus a smooth field near the hole,
! and its divergence is the smooth source (16 pi/3) kappa grad G.
!
! :References: Bowen & York (1980), Phys. Rev. D 21, 2047;
!   Baumgarte & Naculich (2007), Phys. Rev. D 75, 067502; notes D7 (nrsph repository, docs/)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, tt_projection, trumpet_profile
!
 use kinds,           only: dp
 use tt_projection,   only: ipack
 use trumpet_profile, only: trumpet_psi_derivs, smooth_step_derivs
 implicit none

 integer,  parameter :: pmin = -12, pmax = 4      ! range of powers of r
 real(dp), parameter :: pi = 3.1415926535897932384626433832795_dp
 ! the singular conformal factor of a trumpet is cut off between these
 ! radii, in units of the split width s
 real(dp), parameter :: trumpet_r1 = 1._dp, trumpet_r2 = 5._dp
 ! the analytic momentum of a trumpet is left out of the transverse-traceless
 ! projection inside these radii (fully inside the first), in units of s
 real(dp), parameter :: exclude_r1 = 0.5_dp, exclude_r2 = 2._dp
 ! the transverse-traceless field is removed inside mask_r1 m of a trumpet
 ! and kept beyond mask_r2 m, just inside the horizon at 0.78 m
 real(dp), parameter :: mask_r1 = 0.3_dp, mask_r2 = 0.75_dp

 ! a radial function: sum_p [ce(p) erfc + cg(p) g] r^p
 type radial_t
    real(dp) :: ce(pmin:pmax) = 0._dp
    real(dp) :: cg(pmin:pmax) = 0._dp
 end type radial_t

 ! the radial functions of the momentum field and their D-derivatives
 type hole_tables_t
    real(dp) :: s = 0._dp
    type(radial_t) :: fa(0:3), fb(0:4), fc(0:2), fk(0:3), fg(0:2)
 end type hole_tables_t

 public :: hole_tables_t, hole_tables, hole_momentum_field, short_range, radial_derivs
 public :: trumpet_areal_radius, trumpet_conformal, trumpet_scaled, trumpet_range, trumpet_kappa
 public :: trumpet_momentum_field, trumpet_full_momentum, exclusion_profile, exclusion_range
 public :: trumpet_weight, own_cross_term
 public :: horizon_mask, horizon_mask_range

 private

contains

!-----------------------------------------------------------------------
!+
!  D f = (1/r) df/dr of a radial function, for width s
!+
!-----------------------------------------------------------------------
pure function radial_dop(f, s) result(g)
 type(radial_t), intent(in) :: f
 real(dp),       intent(in) :: s
 type(radial_t) :: g
 integer :: p

 do p = pmin + 2, pmax
    ! D(r^p erfc) = p r^(p-2) erfc - r^(p-1) g;  D(r^p g) = p r^(p-2) g - r^p g/s^2
    g%ce(p-2) = g%ce(p-2) + p*f%ce(p)
    g%cg(p-1) = g%cg(p-1) - f%ce(p)
    g%cg(p-2) = g%cg(p-2) + p*f%cg(p)
    g%cg(p)   = g%cg(p)   - f%cg(p)/s**2
 enddo

end function radial_dop

!-----------------------------------------------------------------------
!+
!  Value of a radial function given the powers rp(p) = r^p and the
!  values ec, g of erfc and of the Gaussian
!+
!-----------------------------------------------------------------------
pure real(dp) function radial_eval(f, rp, ec, g)
 type(radial_t), intent(in) :: f
 real(dp),       intent(in) :: rp(pmin:pmax), ec, g

 radial_eval = ec*dot_product(f%ce, rp) + g*dot_product(f%cg, rp)

end function radial_eval

!-----------------------------------------------------------------------
!+
!  Tables of A, B, C = Laplacian(B), the source function kappa of the
!  Bowen-York field (not the trumpet constant) and the Gaussian G with their
!  D-derivatives, for width s
!+
!-----------------------------------------------------------------------
pure subroutine hole_tables(s, tab)
 real(dp),            intent(in)  :: s
 type(hole_tables_t), intent(out) :: tab
 integer :: k

 tab%s = s
 tab%fa(0)%ce(-1) = 1._dp                          ! A = erfc/r
 tab%fb(0)%ce(1)  = 1._dp                          ! B = r erfc
 tab%fc(0)%ce(-1) = 2._dp                          ! C = 2 erfc/r - 4 g + r^2 g/s^2
 tab%fc(0)%cg(0)  = -4._dp
 tab%fc(0)%cg(2)  = 1._dp/s**2
 tab%fk(0)%cg(0)  = 16._dp/3._dp                   ! kappa = (4/3)(4 - r^2/s^2) g
 tab%fk(0)%cg(2)  = -4._dp/(3._dp*s**2)
 tab%fg(0)%cg(0)  = 1._dp/(4._dp*pi*s**2)          ! G = g/(4 pi s^2)
 do k = 1, 2
    tab%fc(k) = radial_dop(tab%fc(k-1), s)
    tab%fg(k) = radial_dop(tab%fg(k-1), s)
 enddo
 do k = 1, 3
    tab%fa(k) = radial_dop(tab%fa(k-1), s)
 enddo
 do k = 1, 4
    tab%fb(k) = radial_dop(tab%fb(k-1), s)
 enddo
 do k = 1, 3
    tab%fk(k) = radial_dop(tab%fk(k-1), s)
 enddo

end subroutine hole_tables

!-----------------------------------------------------------------------
!+
!  Cartesian derivatives of orders 1 to 4 of a radial function with
!  D-derivatives g(1:4) at the point x. Orders above nmax are not set.
!+
!-----------------------------------------------------------------------
pure subroutine cartesian_derivs(nmax, g, x, t1, t2, t3, t4)
 integer,  intent(in)  :: nmax
 real(dp), intent(in)  :: g(4), x(3)
 real(dp), intent(out) :: t1(3), t2(3,3), t3(3,3,3), t4(3,3,3,3)
 real(dp) :: kd(3,3)
 integer  :: i, j, k, l

 kd = 0._dp
 do i = 1, 3
    kd(i,i) = 1._dp
 enddo
 t1 = g(1)*x
 if (nmax < 2) return
 do j = 1, 3
    do i = 1, 3
       t2(i,j) = g(2)*x(i)*x(j) + g(1)*kd(i,j)
    enddo
 enddo
 if (nmax < 3) return
 do k = 1, 3
    do j = 1, 3
       do i = 1, 3
          t3(i,j,k) = g(3)*x(i)*x(j)*x(k) + g(2)*(kd(i,j)*x(k) + kd(i,k)*x(j) + kd(j,k)*x(i))
       enddo
    enddo
 enddo
 if (nmax < 4) return
 do l = 1, 3
    do k = 1, 3
       do j = 1, 3
          do i = 1, 3
             t4(i,j,k,l) = g(4)*x(i)*x(j)*x(k)*x(l) &
                + g(3)*(kd(i,j)*x(k)*x(l) + kd(i,k)*x(j)*x(l) + kd(i,l)*x(j)*x(k) &
                      + kd(j,k)*x(i)*x(l) + kd(j,l)*x(i)*x(k) + kd(k,l)*x(i)*x(j)) &
                + g(2)*(kd(i,j)*kd(k,l) + kd(i,k)*kd(j,l) + kd(i,l)*kd(j,k))
          enddo
       enddo
    enddo
 enddo

end subroutine cartesian_derivs

!-----------------------------------------------------------------------
!+
!  Short-range momentum tensor xf(i,k) and smooth source rho(i) of a
!  hole with momentum p at separation d from it. With grad = .true.
!  their gradients dxf(i,k,l) = d_l X^ik and drho(i,l) = d_l rho^i are
!  returned too.
!+
!-----------------------------------------------------------------------
pure subroutine hole_momentum_field(tab, d, p, grad, xf, rho, dxf, drho)
 type(hole_tables_t), intent(in)  :: tab
 real(dp),            intent(in)  :: d(3), p(3)
 logical,             intent(in)  :: grad
 real(dp),            intent(out) :: xf(3,3), rho(3), dxf(3,3,3), drho(3,3)
 real(dp), parameter :: c0 = 1._dp/(64._dp*pi)
 real(dp) :: rp(pmin:pmax), r, ec, g, ga(4), gb(4), gc(4), gk(4), gg(4), g0
 real(dp) :: a1(3), a2(3,3), b1(3), b2(3,3), b3(3,3,3), b4(3,3,3,3), c1(3), c2(3,3)
 real(dp) :: k1(3), k2(3,3), k3(3,3,3), g1(3), dum2(3,3), dum3(3,3,3), dum4(3,3,3,3)
 real(dp) :: pa, pc, pa2(3), pc2(3)
 integer  :: i, k, l, ip, nextra

 r = norm2(d)
 do ip = pmin, pmax
    rp(ip) = r**ip
 enddo
 ec = erfc(r/(sqrt(2._dp)*tab%s))
 g  = sqrt(2._dp/pi)/tab%s*exp(-0.5_dp*(r/tab%s)**2)
 nextra = merge(1, 0, grad)
 ga = 0._dp; gb = 0._dp; gc = 0._dp; gk = 0._dp; gg = 0._dp
 do i = 1, 1 + nextra
    ga(i) = radial_eval(tab%fa(i), rp, ec, g)
    gc(i) = radial_eval(tab%fc(i), rp, ec, g)
 enddo
 do i = 1, 3 + nextra
    gb(i) = radial_eval(tab%fb(i), rp, ec, g)
 enddo
 do i = 1, 2 + nextra
    gk(i) = radial_eval(tab%fk(i), rp, ec, g)
 enddo
 g0 = radial_eval(tab%fg(0), rp, ec, g)
 if (grad) gg(1) = radial_eval(tab%fg(1), rp, ec, g)
 call cartesian_derivs(1 + nextra, ga, d, a1, a2, dum3, dum4)
 call cartesian_derivs(3 + nextra, gb, d, b1, b2, b3, b4)
 call cartesian_derivs(1 + nextra, gc, d, c1, c2, dum3, dum4)
 call cartesian_derivs(2 + nextra, gk, d, k1, k2, k3, dum4)
 if (grad) call cartesian_derivs(1, gg, d, g1, dum2, dum3, dum4)

 ! X = L V with d_k V^i = [8 p^i d_k A - p^j d_i d_j d_k B]/(64 pi)
 pa = dot_product(p, a1)
 pc = dot_product(p, c1)
 do k = 1, 3
    do i = 1, 3
       xf(i,k) = 8._dp*(p(k)*a1(i) + p(i)*a1(k)) - 2._dp*dot_product(p, b3(:,i,k))
    enddo
    xf(k,k) = xf(k,k) - (8._dp*pa - pc)*2._dp/3._dp
    rho(k)  = 32._dp*pi*p(k)*g0 + dot_product(p, k2(:,k))
 enddo
 xf  = c0*xf
 rho = c0*rho
 dxf = 0._dp; drho = 0._dp
 if (.not.grad) return
 pa2 = matmul(p, a2)
 pc2 = matmul(p, c2)
 do l = 1, 3
    do k = 1, 3
       do i = 1, 3
          dxf(i,k,l) = 8._dp*(p(k)*a2(i,l) + p(i)*a2(k,l)) - 2._dp*dot_product(p, b4(:,i,k,l))
       enddo
       dxf(k,k,l) = dxf(k,k,l) - (8._dp*pa2(l) - pc2(l))*2._dp/3._dp
       drho(k,l)  = 32._dp*pi*p(k)*g1(l) + dot_product(p, k3(:,k,l))
    enddo
 enddo
 dxf  = c0*dxf
 drho = c0*drho

end subroutine hole_momentum_field

!-----------------------------------------------------------------------
!+
!  Radial derivatives f(0:3) of the short-range singular part of the
!  conformal factor of a wormhole of charge m, m erfc(r/(sqrt(2) s))/(2 r)
!+
!-----------------------------------------------------------------------
pure subroutine short_range(m, s, r, f)
 real(dp), intent(in)  :: m, s, r
 real(dp), intent(out) :: f(0:3)
 real(dp) :: ec, g

 ec = erfc(r/(sqrt(2._dp)*s))
 g  = sqrt(2._dp/pi)/s*exp(-0.5_dp*(r/s)**2)      ! minus the derivative of erfc
 f(0) = ec/r
 f(1) = -ec/r**2 - g/r
 f(2) = 2._dp*ec/r**3 + 2._dp*g/r**2 + g/s**2
 f(3) = -6._dp*ec/r**4 - 6._dp*g/r**3 - 2._dp*g/(s**2*r) - g*r/s**4
 f = 0.5_dp*m*f

end subroutine short_range

!-----------------------------------------------------------------------
!+
!  Derivatives up to third order of a radial function with radial
!  derivatives f(0:3) at separation d: gradient df(i), second
!  derivatives d2f(packed ij) and third derivatives d3f(i, packed jk)
!+
!-----------------------------------------------------------------------
pure subroutine radial_derivs(f, d, df, d2f, d3f)
 real(dp), intent(in)  :: f(0:3), d(3)
 real(dp), intent(out) :: df(3), d2f(6), d3f(3,6)
 real(dp) :: r, nv(3), c2, c3, kd(3,3)
 integer  :: i, j, k

 r  = norm2(d)
 nv = d/r
 c2 = f(1)/r
 c3 = f(2)/r - f(1)/r**2
 kd = 0._dp
 do i = 1, 3
    kd(i,i) = 1._dp
 enddo
 df = f(1)*nv
 do k = 1, 3
    do j = 1, k
       d2f(ipack(j,k)) = (f(2) - c2)*nv(j)*nv(k) + c2*kd(j,k)
       do i = 1, 3
          d3f(i,ipack(j,k)) = (f(3) - 3._dp*c3)*nv(i)*nv(j)*nv(k) &
                            + c3*(kd(i,j)*nv(k) + kd(i,k)*nv(j) + kd(j,k)*nv(i))
       enddo
    enddo
 enddo

end subroutine radial_derivs

!-----------------------------------------------------------------------
!+
!  Isotropic radius of the maximal trumpet of mass m at areal radius rr
!  (Baumgarte & Naculich 2007, closed form)
!+
!-----------------------------------------------------------------------
pure real(dp) function trumpet_isotropic_radius(rr, m)
 real(dp), intent(in) :: rr, m
 real(dp) :: s2

 s2 = sqrt(2._dp)
 trumpet_isotropic_radius = 0.25_dp*(2._dp*rr + m + sqrt(4._dp*rr**2 + 4._dp*m*rr + 3._dp*m**2)) &
    *((4._dp + 3._dp*s2)*(2._dp*rr - 3._dp*m) &
     /(8._dp*rr + 6._dp*m + 3._dp*sqrt(8._dp*rr**2 + 8._dp*m*rr + 6._dp*m**2)))**(1._dp/s2)

end function trumpet_isotropic_radius

!-----------------------------------------------------------------------
!+
!  Areal radius rr of the maximal trumpet of mass m at isotropic radius
!  r, by Newton's method in ln r, using d ln r/d rr = 1/(rr f)
!+
!-----------------------------------------------------------------------
pure real(dp) function trumpet_areal_radius(r, m) result(rr)
 real(dp), intent(in) :: r, m
 real(dp) :: f, rnew
 integer  :: it

 rr = max(r*(1._dp + 0.5_dp*m/r)**2, 1.5_dp*m*(1._dp + 1.e-3_dp))
 do it = 1, 100
    f    = sqrt(max(1._dp - 2._dp*m/rr + (27._dp/16._dp)*m**4/rr**4, 0._dp))
    rnew = rr - log(trumpet_isotropic_radius(rr, m)/r)*rr*f
    if (rnew <= 1.5_dp*m) rnew = 0.5_dp*(rr + 1.5_dp*m)
    if (abs(rnew - rr) < 1.e-15_dp*rr) then
       rr = rnew
       exit
    endif
    rr = rnew
 enddo

end function trumpet_areal_radius

!-----------------------------------------------------------------------
!+
!  Range beyond which the singular fields of a trumpet vanish, for split
!  width s
!+
!-----------------------------------------------------------------------
pure real(dp) function trumpet_range(s)
 real(dp), intent(in) :: s

 trumpet_range = trumpet_r2*s

end function trumpet_range

!-----------------------------------------------------------------------
!+
!  Constant kappa of the trumpet momentum X_tr = 2 kappa (3nn - delta)/r^3
!  for a hole of mass m
!+
!-----------------------------------------------------------------------
pure real(dp) function trumpet_kappa(m)
 real(dp), intent(in) :: m

 trumpet_kappa = 3._dp*sqrt(3._dp)*m**2/(128._dp*pi)

end function trumpet_kappa

!-----------------------------------------------------------------------
!+
!  Derivatives f(0:3) of the product of two radial functions from
!  their derivatives a(0:3) and b(0:3)
!+
!-----------------------------------------------------------------------
pure function product_derivs(a, b) result(f)
 real(dp), intent(in) :: a(0:3), b(0:3)
 real(dp) :: f(0:3)

 f(0) = a(0)*b(0)
 f(1) = a(0)*b(1) + a(1)*b(0)
 f(2) = a(0)*b(2) + 2._dp*a(1)*b(1) + a(2)*b(0)
 f(3) = a(0)*b(3) + 3._dp*a(1)*b(2) + 3._dp*a(2)*b(1) + a(3)*b(0)

end function product_derivs

!-----------------------------------------------------------------------
!+
!  Cut-off T(r) of the singular conformal factor of a trumpet and its
!  derivatives: T = 1 inside r1 = s and 0 outside r2 = 5 s
!+
!-----------------------------------------------------------------------
pure function trumpet_cutoff(s, r) result(st)
 real(dp), intent(in) :: s, r
 real(dp) :: st(0:3), w, x

 w = (trumpet_r2 - trumpet_r1)*s
 x = (r - trumpet_r1*s)/w
 ! T = 1 - S(x), with the step S and its derivatives below exp(-100)
 ! outside (0.01, 0.99), where their generated forms would overflow
 st = 0._dp
 if (x >= 0.99_dp) then
    st(0) = 1._dp
 elseif (x > 0.01_dp) then
    call smooth_step_derivs(x, st)
 endif
 st(0)   = 1._dp - st(0)
 st(1:3) = -st(1:3)/(/w, w**2, w**3/)

end function trumpet_cutoff

!-----------------------------------------------------------------------
!+
!  Radial derivatives f(0:3) of the singular conformal factor of a
!  trumpet of mass m, T(r) (Psi_tr(r) - 1), with T the cut-off between
!  s and 5 s. With full = .true. the cut-off is not applied.
!+
!-----------------------------------------------------------------------
pure subroutine trumpet_conformal(m, s, r, full, f)
 real(dp), intent(in)  :: m, s, r
 logical,  intent(in)  :: full
 real(dp), intent(out) :: f(0:3)
 real(dp) :: ps(0:3)

 call trumpet_psi_derivs(r, trumpet_areal_radius(r, m), m, ps)
 ps(0) = ps(0) - 1._dp
 f = ps
 if (.not.full) f = product_derivs(trumpet_cutoff(s, r), ps)

end subroutine trumpet_conformal

!-----------------------------------------------------------------------
!+
!  Singular conformal factor of a trumpet of mass m in a background
!  conformal factor q: the trumpet rescaled to the same geometry,
!
!    f = T(r) [ q Psi_tr(q^2 r) - 1 ] ,
!
!  which satisfies the constraints with the same momentum for any q.
!  Returns its radial derivatives f(0:3) and those of its derivative
!  with respect to q, dfdq(0:2) (dfdq(3) is not available and is zero).
!+
!-----------------------------------------------------------------------
pure subroutine trumpet_scaled(m, s, r, q, f, dfdq)
 real(dp), intent(in)  :: m, s, r, q
 real(dp), intent(out) :: f(0:3), dfdq(0:3)
 real(dp) :: ps(0:3), a(0:3), da(0:3), t(0:3), rs
 integer  :: i

 rs = q**2*r
 call trumpet_psi_derivs(rs, trumpet_areal_radius(rs, m), m, ps)
 do i = 0, 3
    a(i) = q**(2*i+1)*ps(i)
 enddo
 da = 0._dp
 do i = 0, 2
    da(i) = (2*i + 1)*q**(2*i)*ps(i) + 2._dp*q**(2*i+2)*r*ps(i+1)
 enddo
 a(0) = a(0) - 1._dp
 t    = trumpet_cutoff(s, r)
 f    = product_derivs(t, a)
 dfdq = product_derivs(t, da)
 dfdq(3) = 0._dp

end subroutine trumpet_scaled

!-----------------------------------------------------------------------
!+
!  Short-range trumpet momentum xf(i,k) and its smooth source rho(i) at
!  separation d from a hole with constant kappa, and with grad = .true.
!  their gradients dxf(i,k,l) and drho(i,l)
!+
!-----------------------------------------------------------------------
pure subroutine trumpet_momentum_field(tab, d, kappa, grad, xf, rho, dxf, drho)
 type(hole_tables_t), intent(in)  :: tab
 real(dp),            intent(in)  :: d(3), kappa
 logical,             intent(in)  :: grad
 real(dp),            intent(out) :: xf(3,3), rho(3), dxf(3,3,3), drho(3,3)
 real(dp) :: rp(pmin:pmax), r, ec, g, ga(4), gg(4), g0
 real(dp) :: a1(3), a2(3,3), a3(3,3,3), g1(3), g2(3,3), dum3(3,3,3), dum4(3,3,3,3)
 integer  :: i, k, ip, nextra

 r = norm2(d)
 do ip = pmin, pmax
    rp(ip) = r**ip
 enddo
 ec = erfc(r/(sqrt(2._dp)*tab%s))
 g  = sqrt(2._dp/pi)/tab%s*exp(-0.5_dp*(r/tab%s)**2)
 nextra = merge(1, 0, grad)
 ga = 0._dp; gg = 0._dp
 do i = 1, 2 + nextra
    ga(i) = radial_eval(tab%fa(i), rp, ec, g)
 enddo
 do i = 1, 1 + nextra
    gg(i) = radial_eval(tab%fg(i), rp, ec, g)
 enddo
 g0 = radial_eval(tab%fg(0), rp, ec, g)
 call cartesian_derivs(2 + nextra, ga, d, a1, a2, a3, dum4)
 call cartesian_derivs(1 + nextra, gg, d, g1, g2, dum3, dum4)

 ! X = kappa (2 d_i d_j A - (2/3) delta_ij Laplacian(A)), Laplacian(A) = 4 pi G
 xf = 2._dp*kappa*a2
 do k = 1, 3
    xf(k,k) = xf(k,k) - (8._dp*pi/3._dp)*kappa*g0
 enddo
 rho = (16._dp*pi/3._dp)*kappa*g1
 dxf = 0._dp; drho = 0._dp
 if (.not.grad) return
 dxf = 2._dp*kappa*a3
 do k = 1, 3
    dxf(k,k,:) = dxf(k,k,:) - (8._dp*pi/3._dp)*kappa*g1
 enddo
 drho = (16._dp*pi/3._dp)*kappa*g2

end subroutine trumpet_momentum_field

!-----------------------------------------------------------------------
!+
!  Weight w = P^-6 of the conformal factor P = q Psi_tr(q^2 r) of a
!  trumpet of mass m and scale q at radius r (no cut-off), and its
!  derivatives with respect to r and to q
!+
!-----------------------------------------------------------------------
pure subroutine trumpet_weight(m, r, q, w, dwdr, dwdq)
 real(dp), intent(in)  :: m, r, q
 real(dp), intent(out) :: w, dwdr, dwdq
 real(dp) :: ps(0:3), rs, p

 rs = q**2*r
 call trumpet_psi_derivs(rs, trumpet_areal_radius(rs, m), m, ps)
 p    = q*ps(0)
 w    = p**(-6)
 dwdr = -6._dp*w/p*q**3*ps(1)
 dwdq = -6._dp*w/p*(ps(0) + 2._dp*rs*ps(1))

end subroutine trumpet_weight

!-----------------------------------------------------------------------
!+
!  The part of the Hamiltonian constraint that is the product of the
!  trumpet momentum of a hole with its own Bowen-York momentum, for the
!  conformal factor of the hole alone: with momentum p it is c.p,
!
!    c_i = 32 pi w(r) X_tr : X_i ,
!
!  where X_i is the short-range Bowen-York tensor of unit momentum along
!  i and w the weight of trumpet_weight. It is odd in the separation d
!  from the hole. Returns c at d for mass m and scale q, its derivative
!  dcq with respect to q and, with grad = .true., its gradient
!  dc(i,l) = d_l c_i.
!+
!-----------------------------------------------------------------------
pure subroutine own_cross_term(tab, d, m, q, grad, c, dc, dcq)
 type(hole_tables_t), intent(in)  :: tab
 real(dp),            intent(in)  :: d(3), m, q
 logical,             intent(in)  :: grad
 real(dp),            intent(out) :: c(3), dc(3,3), dcq(3)
 real(dp) :: r, w, dwdr, dwdq, xt(3,3), rt(3), dxt(3,3,3), drt(3,3)
 real(dp) :: xf(3,3), rho(3), dxf(3,3,3), drho(3,3), unit(3), xx
 integer  :: i, l

 r = norm2(d)
 call trumpet_weight(m, r, q, w, dwdr, dwdq)
 call trumpet_momentum_field(tab, d, trumpet_kappa(m), grad, xt, rt, dxt, drt)
 dc = 0._dp
 do i = 1, 3
    unit = 0._dp
    unit(i) = 1._dp
    call hole_momentum_field(tab, d, unit, grad, xf, rho, dxf, drho)
    xx = sum(xt*xf)
    c(i)   = 32._dp*pi*w*xx
    dcq(i) = 32._dp*pi*dwdq*xx
    if (.not.grad) cycle
    do l = 1, 3
       dc(i,l) = 32._dp*pi*(dwdr*d(l)/r*xx + w*(sum(dxt(:,:,l)*xf) + sum(xt*dxf(:,:,l))))
    enddo
 enddo

end subroutine own_cross_term

!-----------------------------------------------------------------------
!+
!  The full trumpet momentum X_tr = 2 kappa (3 n n - delta)/r^3 at
!  separation d
!+
!-----------------------------------------------------------------------
pure function trumpet_full_momentum(d, kappa) result(xf)
 real(dp), intent(in) :: d(3), kappa
 real(dp) :: xf(3,3), r, nv(3)
 integer  :: i, k

 r  = norm2(d)
 nv = d/r
 do k = 1, 3
    do i = 1, 3
       xf(i,k) = 3._dp*nv(i)*nv(k)
    enddo
    xf(k,k) = xf(k,k) - 1._dp
 enddo
 xf = 2._dp*kappa*xf/r**3

end function trumpet_full_momentum

!-----------------------------------------------------------------------
!+
!  A smooth step f(0) falling from one for r <= r1 to zero for r >= r2,
!  and its radial derivative f(1)
!+
!-----------------------------------------------------------------------
pure subroutine falling_step(r1, r2, r, f)
 real(dp), intent(in)  :: r1, r2, r
 real(dp), intent(out) :: f(0:1)
 real(dp) :: st(0:3), w, x

 w = r2 - r1
 x = (r - r1)/w
 st = 0._dp
 ! the step is flat to round-off beyond these points, where its
 ! generated derivatives would overflow
 if (x >= 0.99_dp) then
    st(0) = 1._dp
 elseif (x > 0.01_dp) then
    call smooth_step_derivs(x, st)
 endif
 f(0) = 1._dp - st(0)
 f(1) = -st(1)/w

end subroutine falling_step

!-----------------------------------------------------------------------
!+
!  Fraction f(0) of the analytic momentum of a trumpet that is left out
!  of the transverse-traceless projection at radius r, one near the hole
!  and zero beyond exclusion_range, and its radial derivative f(1)
!+
!-----------------------------------------------------------------------
pure subroutine exclusion_profile(s, r, f)
 real(dp), intent(in)  :: s, r
 real(dp), intent(out) :: f(0:1)

 call falling_step(exclude_r1*s, exclude_r2*s, r, f)

end subroutine exclusion_profile

!-----------------------------------------------------------------------
!+
!  Range of the exclusion of a trumpet from the projection
!+
!-----------------------------------------------------------------------
pure real(dp) function exclusion_range(s)
 real(dp), intent(in) :: s

 exclusion_range = exclude_r2*s

end function exclusion_range

!-----------------------------------------------------------------------
!+
!  Fraction f(0) of the transverse-traceless field removed at radius r
!  from a trumpet of mass m, one near the puncture and zero beyond
!  horizon_mask_range, inside the horizon (isotropic radius 0.78 m), and
!  its radial derivative f(1)
!+
!-----------------------------------------------------------------------
pure subroutine horizon_mask(m, r, f)
 real(dp), intent(in)  :: m, r
 real(dp), intent(out) :: f(0:1)

 call falling_step(mask_r1*m, mask_r2*m, r, f)

end subroutine horizon_mask

!-----------------------------------------------------------------------
!+
!  Range of the horizon mask of a trumpet of mass m
!+
!-----------------------------------------------------------------------
pure real(dp) function horizon_mask_range(m)
 real(dp), intent(in) :: m

 horizon_mask_range = mask_r2*m

end function horizon_mask_range

end module puncture_fields
