!--------------------------------------------------------------------------!
! NR code — gravitational-wave extraction and surface integrals
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module gw_extract
!
! Diagnostics of isolated (asymptotically flat) vacuum spacetimes on
! coordinate spheres:
!
!  - the Weyl scalar Psi4 = (E_ij - i B_ij) mbar^i mbar^j from the electric
!    and magnetic parts of the Weyl tensor,
!      E_ij = R_ij - K_ia K^a_j + K K_ij ,   B_ij = eps_(i|^ab D_a K_b|j) ,
!    with mbar = (e_theta - i e_phi)/sqrt(2) of an orthonormal triad built
!    by Gram-Schmidt from the coordinate phi, r and theta directions;
!  - the radiated energy and angular momentum about z,
!      dE/dt   =  r^2/(16 pi) oint |int Psi4 dt|^2 dOmega ,
!      dJz/dt  = -r^2/(16 pi) Re oint (d_phi int Psi4 dt) conj(int int Psi4 dt dt) dOmega ,
!    and the (l,m) = (2,2) mode of Psi4 (spin weight -2);
!  - the ADM mass and angular momentum about z at finite radius,
!      M  = 1/(16 pi) oint (d_j gamma_ij - d_i gamma_jj) n^i dA ,
!      Jz = 1/(8 pi) oint (K_ij - K gamma_ij) phi^j n^i dA .
!
! Fields are given on boxes of 8^3 nodes (spacing h) holding gamma_ij and
! K_ij (6 + 6 components, xx xy xz yy yz zz); a quantity at a point is
! interpolated (cubic Lagrange) from its values at the central 4^3 nodes,
! where it is computed with 4th-order finite differences.
!
! :References: Baker, Campanelli & Lousto (2002) PRD 65, 044001;
!              Ruiz, Alcubierre, Nunez & Takahashi (2008) GRG 40, 1705
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, geom_c
!
 use kinds, only: dp
 use geom_c, only: geom_ricci
 implicit none

 integer, parameter, public :: gw_box = 8
 integer, parameter, public :: gw_nfield = 12

 !--an extraction sphere with its quadrature and running time integrals
 type, public :: gw_sphere
  real(dp) :: r = 0._dp
  integer :: nth = 0, nph = 0, npt = 0
  real(dp), allocatable :: x(:,:), w(:), th(:), ph(:)
  complex(dp), allocatable :: psi_old(:), int1(:), int2(:)
  real(dp) :: t_old = 0._dp, t_start = 0._dp, erad = 0._dp, jrad = 0._dp
  real(dp) :: dedt_old = 0._dp, djdt_old = 0._dp
  logical :: started = .false.
 end type gw_sphere

 public :: gw_psi4_box, gw_adm_box
 public :: gw_sphere_init, gw_sphere_update, gw_sphere_adm, gw_sphere_mode22
 public :: gw_weyl_node
 public :: gw_sphere_pack, gw_sphere_unpack

 private

 real(dp), parameter :: pi = 3.14159265358979323846_dp
 ! symmetric storage (xx, xy, xz, yy, yz, zz)
 integer, parameter :: isym(3, 3) = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])
 ! 4th-order centred first-derivative stencil, times 12
 real(dp), parameter :: c1(-2:2) = [1._dp, -8._dp, 0._dp, 8._dp, -1._dp]
 real(dp), parameter :: c2(-2:2) = [-1._dp, 16._dp, -30._dp, 16._dp, -1._dp]

contains

!----------------------------------------------------------------
!+
!  Psi4 at the point x from a box f(8,8,8,12) of gamma_ij and K_ij whose
!  first node is at xb, with node spacing h. The point must lie between
!  the 4th and 5th nodes in each direction
!+
!----------------------------------------------------------------
complex(dp) function gw_psi4_box(f, xb, h, x) result(psi4)
 real(dp), intent(in) :: f(gw_box, gw_box, gw_box, gw_nfield), xb(3), h, x(3)
 real(dp) :: wx(4), wy(4), wz(4), xn(3)
 integer :: i, j, k

 call cubic_weights(x, xb, h, wx, wy, wz)
 psi4 = (0._dp, 0._dp)
 do k = 1, 4
    do j = 1, 4
       do i = 1, 4
          xn = xb + h*[i + 1, j + 1, k + 1]
          psi4 = psi4 + wx(i)*wy(j)*wz(k)*psi4_node(f, i + 2, j + 2, k + 2, h, xn)
       enddo
    enddo
 enddo

end function gw_psi4_box

!----------------------------------------------------------------
!+
!  Integrands of the ADM surface integrals at the point x from a box:
!  fm_i = d_j gamma_ij - d_i gamma_jj and pk_ij = K_ij - K gamma_ij
!+
!----------------------------------------------------------------
subroutine gw_adm_box(f, xb, h, x, fm, pk)
 real(dp), intent(in) :: f(gw_box, gw_box, gw_box, gw_nfield), xb(3), h, x(3)
 real(dp), intent(out) :: fm(3), pk(3, 3)
 real(dp) :: wx(4), wy(4), wz(4), g(3, 3), kk(3, 3), gi(3, 3), dg(3, 3, 3), wt
 integer :: i, j, k, a

 call cubic_weights(x, xb, h, wx, wy, wz)
 fm = 0._dp
 pk = 0._dp
 do k = 1, 4
    do j = 1, 4
       do i = 1, 4
          wt = wx(i)*wy(j)*wz(k)
          call node_metric(f, i + 2, j + 2, k + 2, g, kk, gi)
          call node_dmetric(f, i + 2, j + 2, k + 2, h, dg)
          do a = 1, 3
             fm(a) = fm(a) + wt*(dg(1, a, 1) + dg(2, a, 2) + dg(3, a, 3) &
                     - (dg(a, 1, 1) + dg(a, 2, 2) + dg(a, 3, 3)))
          enddo
          pk = pk + wt*(kk - sum(gi*kk)*g)
       enddo
    enddo
 enddo

end subroutine gw_adm_box

!----------------------------------------------------------------
!+
!  Cubic Lagrange weights in each direction for the point x, between
!  nodes 4 and 5 of a box whose node 1 is at xb (the 4-point stencil is
!  nodes 3..6)
!+
!----------------------------------------------------------------
pure subroutine cubic_weights(x, xb, h, wx, wy, wz)
 real(dp), intent(in) :: x(3), xb(3), h
 real(dp), intent(out) :: wx(4), wy(4), wz(4)

 wx = lagrange4((x(1) - xb(1))/h - 2._dp)
 wy = lagrange4((x(2) - xb(2))/h - 2._dp)
 wz = lagrange4((x(3) - xb(3))/h - 2._dp)

end subroutine cubic_weights

!----------------------------------------------------------------
!+
!  Weights of the 4-point Lagrange interpolation at s for nodes 0, 1, 2, 3
!+
!----------------------------------------------------------------
pure function lagrange4(s) result(w)
 real(dp), intent(in) :: s
 real(dp) :: w(4)

 w(1) = -s*(s - 1._dp)*(s - 2._dp)/6._dp
 w(2) = (s + 1._dp)*(s - 1._dp)*(s - 2._dp)/2._dp
 w(3) = -(s + 1._dp)*s*(s - 2._dp)/2._dp
 w(4) = (s + 1._dp)*s*(s - 1._dp)/6._dp

end function lagrange4

!----------------------------------------------------------------
!+
!  gamma_ij, K_ij and gamma^ij at a node of the box
!+
!----------------------------------------------------------------
pure subroutine node_metric(f, i, j, k, g, kk, gi)
 real(dp), intent(in) :: f(:,:,:,:)
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: g(3, 3), kk(3, 3), gi(3, 3)
 integer :: a, b

 do b = 1, 3
    do a = 1, 3
       g(a, b) = f(i, j, k, isym(a, b))
       kk(a, b) = f(i, j, k, 6 + isym(a, b))
    enddo
 enddo
 gi = inverse3(g)

end subroutine node_metric

!----------------------------------------------------------------
!+
!  Inverse of a symmetric 3x3 matrix
!+
!----------------------------------------------------------------
pure function inverse3(g) result(gi)
 real(dp), intent(in) :: g(3, 3)
 real(dp) :: gi(3, 3), det

 gi(1, 1) = g(2, 2)*g(3, 3) - g(2, 3)*g(3, 2)
 gi(1, 2) = g(1, 3)*g(3, 2) - g(1, 2)*g(3, 3)
 gi(1, 3) = g(1, 2)*g(2, 3) - g(1, 3)*g(2, 2)
 gi(2, 2) = g(1, 1)*g(3, 3) - g(1, 3)*g(3, 1)
 gi(2, 3) = g(1, 3)*g(2, 1) - g(1, 1)*g(2, 3)
 gi(3, 3) = g(1, 1)*g(2, 2) - g(1, 2)*g(2, 1)
 gi(2, 1) = gi(1, 2)
 gi(3, 1) = gi(1, 3)
 gi(3, 2) = gi(2, 3)
 det = g(1, 1)*gi(1, 1) + g(1, 2)*gi(2, 1) + g(1, 3)*gi(3, 1)
 gi = gi/det

end function inverse3

!----------------------------------------------------------------
!+
!  First derivatives d(c, a, b) = d_c F_ab at a node of the box, of the
!  metric (field offset 0) or of K_ij (offset 6)
!+
!----------------------------------------------------------------
pure subroutine node_dfield(f, i, j, k, h, off, d)
 real(dp), intent(in) :: f(:,:,:,:), h
 integer, intent(in) :: i, j, k, off
 real(dp), intent(out) :: d(3, 3, 3)
 integer :: a, b, s, n

 do b = 1, 3
    do a = 1, 3
       n = off + isym(a, b)
       d(:, a, b) = 0._dp
       do s = -2, 2
          d(1, a, b) = d(1, a, b) + c1(s)*f(i+s, j, k, n)
          d(2, a, b) = d(2, a, b) + c1(s)*f(i, j+s, k, n)
          d(3, a, b) = d(3, a, b) + c1(s)*f(i, j, k+s, n)
       enddo
    enddo
 enddo
 d = d/(12._dp*h)

end subroutine node_dfield

pure subroutine node_dmetric(f, i, j, k, h, dg)
 real(dp), intent(in) :: f(:,:,:,:), h
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: dg(3, 3, 3)

 call node_dfield(f, i, j, k, h, 0, dg)

end subroutine node_dmetric

!----------------------------------------------------------------
!+
!  Second derivatives d2(c, e, a, b) = d_c d_e gamma_ab at a node
!+
!----------------------------------------------------------------
pure subroutine node_d2metric(f, i, j, k, h, d2)
 real(dp), intent(in) :: f(:,:,:,:), h
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: d2(3, 3, 3, 3)
 integer :: a, b, s, q, n, idx(3), dc, de

 do b = 1, 3
    do a = 1, 3
       n = isym(a, b)
       do de = 1, 3
          do dc = 1, 3
             d2(dc, de, a, b) = 0._dp
             if (dc == de) then
                do s = -2, 2
                   idx = [i, j, k]
                   idx(dc) = idx(dc) + s
                   d2(dc, de, a, b) = d2(dc, de, a, b) + c2(s)*f(idx(1), idx(2), idx(3), n)
                enddo
                d2(dc, de, a, b) = d2(dc, de, a, b)/(12._dp*h*h)
             else
                do q = -2, 2
                   do s = -2, 2
                      idx = [i, j, k]
                      idx(dc) = idx(dc) + s
                      idx(de) = idx(de) + q
                      d2(dc, de, a, b) = d2(dc, de, a, b) + c1(s)*c1(q)*f(idx(1), idx(2), idx(3), n)
                   enddo
                enddo
                d2(dc, de, a, b) = d2(dc, de, a, b)/(144._dp*h*h)
             endif
          enddo
       enddo
    enddo
 enddo

end subroutine node_d2metric

!----------------------------------------------------------------
!+
!  Electric and magnetic parts of the Weyl tensor, E_ij and B_ij, at a
!  node of the box, with the metric and its inverse there
!+
!----------------------------------------------------------------
subroutine node_weyl(f, i, j, k, h, g, gi, e, b)
 real(dp), intent(in) :: f(:,:,:,:), h
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: g(3, 3), gi(3, 3), e(3, 3), b(3, 3)
 real(dp) :: kk(3, 3), dg(3, 3, 3), d2g(3, 3, 3, 3), dk(3, 3, 3)
 real(dp) :: ric(3, 3), gam(3, 3, 3), kmix(3, 3), ktr

 call node_metric(f, i, j, k, g, kk, gi)
 call node_dmetric(f, i, j, k, h, dg)
 call node_d2metric(f, i, j, k, h, d2g)
 call node_dfield(f, i, j, k, h, 6, dk)
 call spatial_ricci(g, dg, d2g, ric)
 call christoffel3(gi, dg, gam)
 kmix = matmul(gi, kk)                ! K^a_j
 ktr = kmix(1, 1) + kmix(2, 2) + kmix(3, 3)
 e = ric - matmul(kk, kmix) + ktr*kk
 call magnetic_weyl(g, gi, kk, dk, gam, b)

end subroutine node_weyl

!----------------------------------------------------------------
!+
!  Psi4 = (E_ij - i B_ij) mbar^i mbar^j at position xn from the Weyl
!  tensor and the metric there
!+
!----------------------------------------------------------------
complex(dp) function psi4_from_weyl(g, gi, e, b, xn) result(psi4)
 real(dp), intent(in) :: g(3, 3), gi(3, 3), e(3, 3), b(3, 3), xn(3)
 real(dp) :: etheta(3), ephi(3), erad(3)
 complex(dp) :: mbar(3)
 integer :: a, c

 call triad(g, gi, xn, erad, etheta, ephi)
 mbar = cmplx(etheta, -ephi, kind=dp)/sqrt(2._dp)
 psi4 = (0._dp, 0._dp)
 do c = 1, 3
    do a = 1, 3
       psi4 = psi4 + cmplx(e(a, c), -b(a, c), kind=dp)*mbar(a)*mbar(c)
    enddo
 enddo

end function psi4_from_weyl

!----------------------------------------------------------------
!+
!  Psi4 at a node of the box at position xn
!+
!----------------------------------------------------------------
complex(dp) function psi4_node(f, i, j, k, h, xn) result(psi4)
 real(dp), intent(in) :: f(:,:,:,:), h, xn(3)
 integer, intent(in) :: i, j, k
 real(dp) :: g(3, 3), gi(3, 3), e(3, 3), b(3, 3)

 call node_weyl(f, i, j, k, h, g, gi, e, b)
 psi4 = psi4_from_weyl(g, gi, e, b, xn)

end function psi4_node

!----------------------------------------------------------------
!+
!  Curvature at node (i,j,k) at position xn of an array f(:,:,:,12) of
!  gamma_ij and K_ij with spacing h (two nodes beyond it on each side):
!  Psi4 (zero at the origin, where the radial triad is undefined) and
!  the invariants of the electric and magnetic parts of the Weyl tensor,
!  inv = [E_ij E^ij, B_ij B^ij, E_ij B^ij]. In vacuum the Kretschmann
!  scalar is 8 (E_ij E^ij - B_ij B^ij) and the Chern-Pontryagin scalar
!  16 E_ij B^ij
!+
!----------------------------------------------------------------
subroutine gw_weyl_node(f, i, j, k, h, xn, psi4, inv)
 real(dp), intent(in) :: f(:,:,:,:), h, xn(3)
 integer, intent(in) :: i, j, k
 complex(dp), intent(out) :: psi4
 real(dp), intent(out) :: inv(3)
 real(dp) :: g(3, 3), gi(3, 3), e(3, 3), b(3, 3), eup(3, 3), bup(3, 3)

 call node_weyl(f, i, j, k, h, g, gi, e, b)
 psi4 = (0._dp, 0._dp)
 if (norm2(xn) > 0._dp) psi4 = psi4_from_weyl(g, gi, e, b, xn)
 eup = matmul(gi, matmul(e, gi))
 bup = matmul(gi, matmul(b, gi))
 inv = [sum(e*eup), sum(b*bup), sum(e*bup)]

end subroutine gw_weyl_node

!----------------------------------------------------------------
!+
!  Ricci tensor of the 3-metric, from the generated 4D kernel applied
!  to the static metric -dt^2 + gamma_ij dx^i dx^j
!+
!----------------------------------------------------------------
subroutine spatial_ricci(g, dg, d2g, ric)
 real(dp), intent(in) :: g(3, 3), dg(3, 3, 3), d2g(3, 3, 3, 3)
 real(dp), intent(out) :: ric(3, 3)
 real(dp) :: g4(0:3, 0:3), dg4(0:3, 0:3, 0:3), d2g4(0:3, 0:3, 0:3, 0:3), r4(0:3, 0:3)
 integer :: a, b, c

 g4 = 0._dp
 g4(0, 0) = -1._dp
 g4(1:3, 1:3) = g
 dg4 = 0._dp
 d2g4 = 0._dp
 do b = 1, 3
    do a = 1, 3
       do c = 1, 3
          dg4(a, b, c) = dg(c, a, b)
          d2g4(a, b, c, 1:3) = d2g(c, :, a, b)
       enddo
    enddo
 enddo
 call geom_ricci(g4, dg4, d2g4, r4)
 ric = r4(1:3, 1:3)

end subroutine spatial_ricci

!----------------------------------------------------------------
!+
!  Christoffel symbols gam(c, a, b) = Gamma^c_ab of the 3-metric
!+
!----------------------------------------------------------------
pure subroutine christoffel3(gi, dg, gam)
 real(dp), intent(in) :: gi(3, 3), dg(3, 3, 3)
 real(dp), intent(out) :: gam(3, 3, 3)
 real(dp) :: low(3)
 integer :: a, b, d

 do b = 1, 3
    do a = 1, 3
       ! Gamma_dab = (d_a g_db + d_b g_da - d_d g_ab)/2
       do d = 1, 3
          low(d) = 0.5_dp*(dg(a, d, b) + dg(b, d, a) - dg(d, a, b))
       enddo
       gam(:, a, b) = matmul(gi, low)
    enddo
 enddo

end subroutine christoffel3

!----------------------------------------------------------------
!+
!  Magnetic part of the Weyl tensor B_ij = eps_(i|^ab D_a K_b|j), with
!  eps_iab = sqrt(gamma) [iab]
!+
!----------------------------------------------------------------
pure subroutine magnetic_weyl(g, gi, kk, dk, gam, b)
 real(dp), intent(in) :: g(3, 3), gi(3, 3), kk(3, 3), dk(3, 3, 3), gam(3, 3, 3)
 real(dp), intent(out) :: b(3, 3)
 real(dp) :: dkc(3, 3, 3), sdet, epsup(3, 3, 3), bb(3, 3)
 integer :: a, c, i, j, p

 ! covariant derivative dkc(a, c, j) = D_a K_cj
 do j = 1, 3
    do c = 1, 3
       do a = 1, 3
          dkc(a, c, j) = dk(a, c, j)
          do p = 1, 3
             dkc(a, c, j) = dkc(a, c, j) - gam(p, a, c)*kk(p, j) - gam(p, a, j)*kk(c, p)
          enddo
       enddo
    enddo
 enddo
 ! eps_i^ac = gamma^ad gamma^ce eps_ide, stored as epsup(i, a, c)
 sdet = sqrt(g(1, 1)*(g(2, 2)*g(3, 3) - g(2, 3)**2) - g(1, 2)*(g(1, 2)*g(3, 3) - g(2, 3)*g(1, 3)) &
        + g(1, 3)*(g(1, 2)*g(2, 3) - g(2, 2)*g(1, 3)))
 do c = 1, 3
    do a = 1, 3
       do i = 1, 3
          epsup(i, a, c) = sdet*eps_contract(gi(a, :), gi(c, :), i)
       enddo
    enddo
 enddo
 do j = 1, 3
    do i = 1, 3
       bb(i, j) = sum(epsup(i, :, :)*dkc(:, :, j))
    enddo
 enddo
 b = 0.5_dp*(bb + transpose(bb))

end subroutine magnetic_weyl

!----------------------------------------------------------------
!+
!  [i d e] u_d v_e = (u x v)_i, the Levi-Civita symbol contracted with two
!  vectors
!+
!----------------------------------------------------------------
pure real(dp) function eps_contract(u, v, i)
 real(dp), intent(in) :: u(3), v(3)
 integer, intent(in) :: i
 real(dp) :: w(3)

 w = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
 eps_contract = w(i)

end function eps_contract

!----------------------------------------------------------------
!+
!  Orthonormal triad (with respect to gamma) at x by Gram-Schmidt from
!  the coordinate directions phi = (-y, x, 0), r = x and
!  theta^i = sqrt(gamma) gamma^ia eps_abc phi^b r^c
!+
!----------------------------------------------------------------
pure subroutine triad(g, gi, x, erad, etheta, ephi)
 real(dp), intent(in) :: g(3, 3), gi(3, 3), x(3)
 real(dp), intent(out) :: erad(3), etheta(3), ephi(3)
 real(dp) :: v(3), sdet
 integer :: i

 ephi = [-x(2), x(1), 0._dp]
 if (norm2(ephi) < 1.e-10_dp*norm2(x)) ephi = [1._dp, 0._dp, 0._dp]
 ephi = ephi/sqrt(dot_product(ephi, matmul(g, ephi)))
 erad = x - dot_product(x, matmul(g, ephi))*ephi
 erad = erad/sqrt(dot_product(erad, matmul(g, erad)))
 sdet = sqrt(g(1, 1)*(g(2, 2)*g(3, 3) - g(2, 3)**2) - g(1, 2)*(g(1, 2)*g(3, 3) - g(2, 3)*g(1, 3)) &
        + g(1, 3)*(g(1, 2)*g(2, 3) - g(2, 2)*g(1, 3)))
 do i = 1, 3
    v(i) = eps_contract(ephi, erad, i)
 enddo
 etheta = sdet*matmul(gi, v)
 etheta = etheta - dot_product(etheta, matmul(g, ephi))*ephi - dot_product(etheta, matmul(g, erad))*erad
 etheta = etheta/sqrt(dot_product(etheta, matmul(g, etheta)))

end subroutine triad

!----------------------------------------------------------------
!+
!  Set up an extraction sphere of radius r with nth Gauss-Legendre
!  points in theta and nph uniform points in phi; the time integrals of
!  Psi4 start at t_start (after the initial burst of junk radiation)
!+
!----------------------------------------------------------------
subroutine gw_sphere_init(s, r, nth, nph, t_start)
 type(gw_sphere), intent(inout) :: s
 real(dp), intent(in) :: r, t_start
 integer, intent(in) :: nth, nph
 real(dp) :: mu(nth), wmu(nth), phi
 integer :: i, j, n

 s%r = r
 s%nth = nth
 s%nph = nph
 s%npt = nth*nph
 s%t_start = t_start
 if (allocated(s%x)) deallocate(s%x, s%w, s%th, s%ph, s%psi_old, s%int1, s%int2)
 allocate(s%x(3, s%npt), s%w(s%npt), s%th(s%npt), s%ph(s%npt))
 allocate(s%psi_old(s%npt), s%int1(s%npt), s%int2(s%npt))
 call gauss_legendre(nth, mu, wmu)
 n = 0
 do j = 1, nph
    phi = 2._dp*pi*(j - 0.5_dp)/nph
    do i = 1, nth
       n = n + 1
       s%th(n) = acos(mu(i))
       s%ph(n) = phi
       s%w(n) = wmu(i)*2._dp*pi/nph
       s%x(:, n) = r*[sin(s%th(n))*cos(phi), sin(s%th(n))*sin(phi), mu(i)]
    enddo
 enddo
 s%int1 = (0._dp, 0._dp)
 s%int2 = (0._dp, 0._dp)
 s%erad = 0._dp
 s%jrad = 0._dp
 s%started = .false.

end subroutine gw_sphere_init

!----------------------------------------------------------------
!+
!  Gauss-Legendre nodes and weights on [-1, 1] by Newton iteration
!+
!----------------------------------------------------------------
pure subroutine gauss_legendre(n, x, w)
 integer, intent(in) :: n
 real(dp), intent(out) :: x(n), w(n)
 real(dp) :: z, p0, p1, p2, dp1
 integer :: i, k, it

 do i = 1, n
    z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
    do it = 1, 100
       p0 = 1._dp
       p1 = z
       do k = 2, n
          p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
          p0 = p1
          p1 = p2
       enddo
       ! p1 = P_n(z), p0 = P_(n-1)(z)
       dp1 = n*(z*p1 - p0)/(z*z - 1._dp)
       if (abs(p1/dp1) < 1.e-15_dp) exit
       z = z - p1/dp1
    enddo
    x(i) = z
    w(i) = 2._dp/((1._dp - z*z)*dp1*dp1)
 enddo

end subroutine gauss_legendre

!----------------------------------------------------------------
!+
!  Add the values psi4(npt) at the points of the sphere at time t to the
!  time integrals (trapezoidal rule), and return the energy and angular
!  momentum fluxes; the radiated totals accumulate in s%erad and s%jrad
!+
!----------------------------------------------------------------
subroutine gw_sphere_update(s, t, psi4, dedt, djdt)
 type(gw_sphere), intent(inout) :: s
 real(dp), intent(in) :: t
 complex(dp), intent(in) :: psi4(:)
 real(dp), intent(out) :: dedt, djdt
 complex(dp) :: int1_old(s%npt)
 real(dp) :: dt

 dedt = 0._dp
 djdt = 0._dp
 if (t < s%t_start) return
 if (.not. s%started) then
    s%started = .true.
    s%t_old = t
    s%psi_old = psi4
    s%dedt_old = 0._dp
    s%djdt_old = 0._dp
    return
 endif
 dt = t - s%t_old
 int1_old = s%int1
 s%int1 = s%int1 + 0.5_dp*dt*(psi4 + s%psi_old)
 s%int2 = s%int2 + 0.5_dp*dt*(s%int1 + int1_old)
 dedt = s%r**2/(16._dp*pi)*sum(s%w*abs(s%int1)**2)
 djdt = -s%r**2/(16._dp*pi)*sum(s%w*real(dphi(s, s%int1)*conjg(s%int2), dp))
 s%erad = s%erad + 0.5_dp*dt*(dedt + s%dedt_old)
 s%jrad = s%jrad + 0.5_dp*dt*(djdt + s%djdt_old)
 s%t_old = t
 s%psi_old = psi4
 s%dedt_old = dedt
 s%djdt_old = djdt

end subroutine gw_sphere_update

!----------------------------------------------------------------
!+
!  State of the running time integrals of a sphere as an array of
!  reals (e.g. to restart from a dump), and the reverse for a sphere
!  set up with the same points
!+
!----------------------------------------------------------------
function gw_sphere_pack(s) result(a)
 type(gw_sphere), intent(in) :: s
 real(dp), allocatable :: a(:)

 a = [s%t_old, s%t_start, s%erad, s%jrad, s%dedt_old, s%djdt_old, merge(1._dp, 0._dp, s%started), &
      real(s%psi_old, dp), aimag(s%psi_old), real(s%int1, dp), aimag(s%int1), real(s%int2, dp), aimag(s%int2)]

end function gw_sphere_pack

subroutine gw_sphere_unpack(s, a, ierr)
 type(gw_sphere), intent(inout) :: s
 real(dp), intent(in) :: a(:)
 integer, intent(out) :: ierr
 integer :: n

 n = s%npt
 ierr = 0
 if (size(a) /= 7 + 6*n) then
    ierr = 1
    return
 endif
 s%t_old = a(1)
 s%t_start = a(2)
 s%erad = a(3)
 s%jrad = a(4)
 s%dedt_old = a(5)
 s%djdt_old = a(6)
 s%started = (a(7) > 0.5_dp)
 s%psi_old = cmplx(a(8:7+n), a(8+n:7+2*n), kind=dp)
 s%int1 = cmplx(a(8+2*n:7+3*n), a(8+3*n:7+4*n), kind=dp)
 s%int2 = cmplx(a(8+4*n:7+5*n), a(8+5*n:7+6*n), kind=dp)

end subroutine gw_sphere_unpack

!----------------------------------------------------------------
!+
!  Derivative with respect to phi of a field on the sphere (4th-order
!  periodic differences along each ring of constant theta)
!+
!----------------------------------------------------------------
function dphi(s, f) result(df)
 type(gw_sphere), intent(in) :: s
 complex(dp), intent(in) :: f(:)
 complex(dp) :: df(size(f))
 real(dp) :: h
 integer :: i, j, jm2, jm1, jp1, jp2

 h = 2._dp*pi/s%nph
 do j = 1, s%nph
    jm2 = modulo(j - 3, s%nph)
    jm1 = modulo(j - 2, s%nph)
    jp1 = modulo(j, s%nph)
    jp2 = modulo(j + 1, s%nph)
    do i = 1, s%nth
       df(i + (j-1)*s%nth) = (f(i + jm2*s%nth) - 8._dp*f(i + jm1*s%nth) &
                            + 8._dp*f(i + jp1*s%nth) - f(i + jp2*s%nth))/(12._dp*h)
    enddo
 enddo

end function dphi

!----------------------------------------------------------------
!+
!  The (2,2) mode of Psi4, oint Psi4 conj(Y^-2_22) dOmega
!+
!----------------------------------------------------------------
complex(dp) function gw_sphere_mode22(s, psi4) result(c22)
 type(gw_sphere), intent(in) :: s
 complex(dp), intent(in) :: psi4(:)
 complex(dp) :: y22(s%npt)

 y22 = sqrt(5._dp/(64._dp*pi))*(1._dp + cos(s%th))**2*exp(cmplx(0._dp, 2._dp*s%ph, kind=dp))
 c22 = sum(s%w*psi4*conjg(y22))

end function gw_sphere_mode22

!----------------------------------------------------------------
!+
!  ADM mass and angular momentum about z from the integrands at the
!  points of the sphere, fm(3,npt) and pk(3,3,npt) (see gw_adm_box)
!+
!----------------------------------------------------------------
subroutine gw_sphere_adm(s, fm, pk, madm, jz)
 type(gw_sphere), intent(in) :: s
 real(dp), intent(in) :: fm(:,:), pk(:,:,:)
 real(dp), intent(out) :: madm, jz
 real(dp) :: n(3), phiv(3)
 integer :: p

 madm = 0._dp
 jz = 0._dp
 do p = 1, s%npt
    n = s%x(:, p)/s%r
    phiv = [-s%x(2, p), s%x(1, p), 0._dp]
    madm = madm + s%w(p)*dot_product(fm(:, p), n)
    jz = jz + s%w(p)*dot_product(n, matmul(pk(:, :, p), phiv))
 enddo
 madm = madm*s%r**2/(16._dp*pi)
 jz = jz*s%r**2/(8._dp*pi)

end subroutine gw_sphere_adm

end module gw_extract
