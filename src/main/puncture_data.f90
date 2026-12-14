!--------------------------------------------------------------------------!
! NR code — Bowen-York puncture initial data for black-hole binaries
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module puncture_data
!
! Conformally flat, maximal (K = 0) initial data for npunc black holes
! with momenta P_i and spins S_i: gamma_ij = psi^4 delta_ij and
! K_ij = psi^-2 Abar_ij, with the Bowen-York extrinsic curvature
!
!   Abar_ij = sum_a 3/(2 r^2) [P_i n_j + P_j n_i - (delta_ij - n_i n_j) P.n]
!           + 3/r^3 [eps_kil S^l n^k n_j + eps_kjl S^l n^k n_i] ,
!
! and the conformal factor psi = 1 + sum_a m_a/(2 r_a) + u of Brandt &
! Bruegmann, where the regular part u solves
!
!   Laplacian(u) + beta (1 + alpha (1 + u))^-7 = 0 ,
!   1/alpha = sum_a m_a/(2 r_a),  beta = alpha^7 Abar_ij Abar^ij / 8 .
!
! The equation is solved with Newton iterations, each a conjugate-gradient
! solve of the linearised equation, on nested cubic boxes about the origin
! (each half the width of the previous one, all of 2 nh + 1 nodes per
! dimension) with a second-order Laplacian. The outermost box has
! u = c/r on its faces, with c from the volume integral of the source
! (Gauss's law), and each inner box takes its faces from the next coarser
! one; the coarse boxes then take the finer solution where they overlap
! through a full-approximation (tau) correction, and the cycle is repeated
! until the masses of the punctures converge.
!
! The bare masses m_a are adjusted so that the ADM mass of each puncture
! measured at its other asymptotic end, M_a = m_a (1 + u_a + sum_b m_b/(2 d_ab)),
! takes a prescribed value.
!
! :References: Bowen & York (1980) PRD 21, 2047;
!              Brandt & Bruegmann (1997) PRL 78, 3606;
!              Healy et al. (2017) CQG 34, 145011 (quasi-circular momenta)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: max_punc = 4

 public :: puncture_solve
 public :: puncture_adm_at
 public :: puncture_bare_mass, puncture_adm_mass, puncture_mass_at_end
 public :: pn_circular_momentum

 private

 real(dp), parameter :: pi = 3.14159265358979323846_dp

 !--a box of the nested solver: nodes x = -w + i h, i = 0..2 nh, about the origin
 type :: box_t
  integer :: nh = 0
  real(dp) :: w = 0._dp, h = 0._dp
  real(dp), allocatable :: u(:,:,:)      ! regular part of the conformal factor
  real(dp), allocatable :: alp(:,:,:)    ! alpha = 1/(sum m/(2r))
  real(dp), allocatable :: bet(:,:,:)    ! beta = alpha^7 Abar_ij Abar^ij / 8
  real(dp), allocatable :: tau(:,:,:)    ! coarse-fine correction where a finer box overlaps
  logical, allocatable :: fixed(:,:,:)   ! nodes on the faces
 end type box_t

 type(box_t), allocatable :: boxes(:)
 integer :: npunc = 0
 real(dp) :: mbare(max_punc) = 0._dp, xp(3, max_punc) = 0._dp
 real(dp) :: pp(3, max_punc) = 0._dp, sp(3, max_punc) = 0._dp
 ! u = cfar/r outside the outermost box
 real(dp) :: cfar = 0._dp

contains

!----------------------------------------------------------------
!+
!  Solve for the initial data of n punctures at positions x(3,n) with
!  momenta p(3,n) and spins s(3,n), adjusting the bare masses until the
!  mass of each puncture is madm(n) (to a relative tolerance tol). The
!  innermost box has half-width wfine and there are nbox boxes of
!  2 nh + 1 nodes per dimension. ierr /= 0 if the iterations fail
!+
!----------------------------------------------------------------
subroutine puncture_solve(n, x, p, s, madm, wfine, nh, nbox, tol, ierr, verbose)
 integer, intent(in) :: n, nh, nbox
 real(dp), intent(in) :: x(3, n), p(3, n), s(3, n), madm(n), wfine, tol
 integer, intent(out) :: ierr
 logical, intent(in), optional :: verbose
 integer, parameter :: maxmass = 30, maxcycle = 20
 real(dp) :: mnow(max_punc), mold(max_punc)
 integer :: it, icyc, k
 logical :: talk

 talk = .false.
 if (present(verbose)) talk = verbose
 ierr = 0
 if (n > max_punc .or. n < 1) then
    ierr = 1
    return
 endif
 npunc = n
 xp(:, 1:n) = x
 pp(:, 1:n) = p
 sp(:, 1:n) = s
 mbare(1:n) = madm
 cfar = 0._dp
 call alloc_boxes(nbox, nh, wfine)

 do it = 1, maxmass
    do k = 1, nbox
       call set_coefficients(boxes(k))
    enddo
    ! cycles over the boxes until the puncture masses no longer change
    mold = 0._dp
    do icyc = 1, maxcycle
       cfar = source_integral()/(4._dp*pi)
       do k = 1, nbox
          call set_box_faces(k)
          call newton_solve(boxes(k), ierr)
          if (ierr /= 0) return
       enddo
       do k = nbox, 2, -1
          call inject(boxes(k), boxes(k-1))
       enddo
       do k = 1, n
          mnow(k) = puncture_mass_at_end(k)
       enddo
       if (all(abs(mnow(1:n) - mold(1:n)) < 0.1_dp*tol*madm)) exit
       mold(1:n) = mnow(1:n)
    enddo
    if (talk) write(*,'(a,i3,a,i3,a,4(1x,es14.7))') ' puncture data: iteration ', it, &
       ' cycles ', min(icyc, maxcycle), '  M_a =', mnow(1:n)
    if (all(abs(mnow(1:n) - madm) < tol*madm)) return
    mbare(1:n) = mbare(1:n)*madm/mnow(1:n)
 enddo
 ierr = 2

end subroutine puncture_solve

!----------------------------------------------------------------
!+
!  Allocate the nested boxes, outermost first, the innermost of
!  half-width wfine
!+
!----------------------------------------------------------------
subroutine alloc_boxes(nbox, nh, wfine)
 integer, intent(in) :: nbox, nh
 real(dp), intent(in) :: wfine
 integer :: k, m

 if (allocated(boxes)) deallocate(boxes)
 allocate(boxes(nbox))
 m = 2*nh
 do k = 1, nbox
    boxes(k)%nh = nh
    boxes(k)%w = wfine*2._dp**(nbox - k)
    boxes(k)%h = boxes(k)%w/nh
    allocate(boxes(k)%u(0:m, 0:m, 0:m), boxes(k)%alp(0:m, 0:m, 0:m), &
             boxes(k)%bet(0:m, 0:m, 0:m), boxes(k)%tau(0:m, 0:m, 0:m), boxes(k)%fixed(0:m, 0:m, 0:m))
    boxes(k)%u = 0._dp
    boxes(k)%tau = 0._dp
    boxes(k)%fixed = .false.
    boxes(k)%fixed(0, :, :) = .true.
    boxes(k)%fixed(m, :, :) = .true.
    boxes(k)%fixed(:, 0, :) = .true.
    boxes(k)%fixed(:, m, :) = .true.
    boxes(k)%fixed(:, :, 0) = .true.
    boxes(k)%fixed(:, :, m) = .true.
 enddo

end subroutine alloc_boxes

!----------------------------------------------------------------
!+
!  Coordinates of node i of a box (the same in each dimension)
!+
!----------------------------------------------------------------
pure real(dp) function node_x(b, i)
 type(box_t), intent(in) :: b
 integer, intent(in) :: i

 node_x = -b%w + i*b%h

end function node_x

!----------------------------------------------------------------
!+
!  alpha and beta at the nodes of a box for the current bare masses
!+
!----------------------------------------------------------------
subroutine set_coefficients(b)
 type(box_t), intent(inout) :: b
 real(dp) :: x(3), aij(3, 3), psi0
 integer :: i, j, k, m

 m = 2*b%nh
 !$omp parallel do default(shared) collapse(2) private(i, j, k, x, aij, psi0)
 do k = 0, m
    do j = 0, m
       do i = 0, m
          x = [node_x(b, i), node_x(b, j), node_x(b, k)]
          call singular_part(x, psi0)
          b%alp(i, j, k) = 1._dp/max(psi0, tiny(psi0))
          call bowen_york(x, aij)
          b%bet(i, j, k) = b%alp(i, j, k)**7*sum(aij*aij)/8._dp
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine set_coefficients

!----------------------------------------------------------------
!+
!  The singular part sum_a m_a/(2 r_a) of the conformal factor
!+
!----------------------------------------------------------------
pure subroutine singular_part(x, s)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: s
 integer :: a

 s = 0._dp
 do a = 1, npunc
    s = s + mbare(a)/(2._dp*max(norm2(x - xp(:, a)), tiny(s)))
 enddo

end subroutine singular_part

!----------------------------------------------------------------
!+
!  Bowen-York conformal extrinsic curvature Abar_ij at a point (zero at
!  the punctures themselves)
!+
!----------------------------------------------------------------
pure subroutine bowen_york(x, aij)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: aij(3, 3)
 real(dp) :: nv(3), r, pn, sxn(3)
 integer :: a, i, j

 aij = 0._dp
 do a = 1, npunc
    r = norm2(x - xp(:, a))
    if (r <= 0._dp) cycle
    nv = (x - xp(:, a))/r
    pn = dot_product(pp(:, a), nv)
    ! (S x n)_i = eps_ilk S^l n^k, so eps_kil S^l n^k = (S x n)_i
    sxn = cross(sp(:, a), nv)
    do j = 1, 3
       do i = 1, 3
          aij(i, j) = aij(i, j) + 1.5_dp/r**2*(pp(i, a)*nv(j) + pp(j, a)*nv(i) &
                    - (delta(i, j) - nv(i)*nv(j))*pn) &
                    + 3._dp/r**3*(sxn(i)*nv(j) + sxn(j)*nv(i))
       enddo
    enddo
 enddo

end subroutine bowen_york

pure real(dp) function delta(i, j)
 integer, intent(in) :: i, j

 delta = merge(1._dp, 0._dp, i == j)

end function delta

pure function cross(a, b) result(c)
 real(dp), intent(in) :: a(3), b(3)
 real(dp) :: c(3)

 c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]

end function cross

!----------------------------------------------------------------
!+
!  Face values of box k: u = cfar/r for the outermost box, otherwise
!  interpolated from the next coarser box
!+
!----------------------------------------------------------------
subroutine set_box_faces(k)
 integer, intent(in) :: k
 integer :: i, j, l, m
 real(dp) :: x(3)

 m = 2*boxes(k)%nh
 associate(b => boxes(k))
    !$omp parallel do default(shared) collapse(2) private(i, j, l, x)
    do l = 0, m
       do j = 0, m
          do i = 0, m
             if (.not. on_face(i, j, l, m)) cycle
             x = [node_x(b, i), node_x(b, j), node_x(b, l)]
             if (k == 1) then
                b%u(i, j, l) = cfar/norm2(x)
             else
                b%u(i, j, l) = box_interp(boxes(k-1), x)
             endif
          enddo
       enddo
    enddo
    !$omp end parallel do
 end associate

end subroutine set_box_faces

!----------------------------------------------------------------
!+
!  Volume integral of the source beta (1 + alpha (1 + u))^-7, each region
!  taken from the finest box covering it. By Gauss's law u = cfar/r far
!  away with cfar = (this integral)/(4 pi), the source falling off as r^-4
!+
!----------------------------------------------------------------
real(dp) function source_integral() result(total)
 integer :: k, i, j, l, m
 real(dp) :: x(3), winner, sk, wsurf

 total = 0._dp
 do k = 1, size(boxes)
    associate(b => boxes(k))
       m = 2*b%nh
       winner = -1._dp
       if (k < size(boxes)) winner = boxes(k+1)%w
       sk = 0._dp
       !$omp parallel do default(shared) collapse(2) private(i, j, l, x, wsurf) reduction(+:sk)
       do l = 0, m
          do j = 0, m
             do i = 0, m
                x = [node_x(b, i), node_x(b, j), node_x(b, l)]
                if (all(abs(x) < winner - 0.25_dp*b%h)) cycle
                ! nodes on the surface of the finer box share their volume with it
                wsurf = merge(0.5_dp, 1._dp, all(abs(x) < winner + 0.25_dp*b%h))
                sk = sk + wsurf*face_weight(i, m)*face_weight(j, m)*face_weight(l, m)*source(b, i, j, l)
             enddo
          enddo
       enddo
       !$omp end parallel do
       total = total + sk*b%h**3
    end associate
 enddo

end function source_integral

!----------------------------------------------------------------
!+
!  Trapezoidal weight of node i of 0..m (half on the faces)
!+
!----------------------------------------------------------------
pure real(dp) function face_weight(i, m)
 integer, intent(in) :: i, m

 face_weight = merge(0.5_dp, 1._dp, i == 0 .or. i == m)

end function face_weight

pure logical function on_face(i, j, k, m)
 integer, intent(in) :: i, j, k, m

 on_face = (i == 0 .or. j == 0 .or. k == 0 .or. i == m .or. j == m .or. k == m)

end function on_face

!----------------------------------------------------------------
!+
!  Full-approximation coarse-fine coupling: copy the solution of a fine
!  box onto the coincident nodes of the next coarser box and set the
!  coarse correction tau = F_coarse(u_fine) there, so that the coarse
!  equation F_coarse(u) = tau is solved by the fine solution inside the
!  fine box (where F_fine(u_fine) = 0) and the coarse box sees its
!  effect on the far field
!+
!----------------------------------------------------------------
subroutine inject(fine, coarse)
 type(box_t), intent(in) :: fine
 type(box_t), intent(inout) :: coarse
 integer :: i, j, k, lo, hi
 real(dp) :: h2

 ! the fine box spans the coarse nodes nh/2 .. 3 nh/2 (fine node 2(i - lo))
 lo = coarse%nh/2
 hi = lo + fine%nh
 h2 = coarse%h**2
 do k = lo, hi
    do j = lo, hi
       do i = lo, hi
          coarse%u(i, j, k) = fine%u(2*(i-lo), 2*(j-lo), 2*(k-lo))
       enddo
    enddo
 enddo
 coarse%tau = 0._dp
 do k = lo + 1, hi - 1
    do j = lo + 1, hi - 1
       do i = lo + 1, hi - 1
          coarse%tau(i, j, k) = lap(coarse%u, i, j, k, h2) + source(coarse, i, j, k)
       enddo
    enddo
 enddo

end subroutine inject

!----------------------------------------------------------------
!+
!  Source term beta (1 + alpha (1 + u))^-7 at a node
!+
!----------------------------------------------------------------
pure real(dp) function source(b, i, j, k)
 type(box_t), intent(in) :: b
 integer, intent(in) :: i, j, k

 source = b%bet(i, j, k)/(1._dp + b%alp(i, j, k)*(1._dp + b%u(i, j, k)))**7

end function source

!----------------------------------------------------------------
!+
!  Newton iterations for u on one box (the fixed nodes are kept), each
!  linear step solved by preconditioned conjugate gradients. For the
!  outermost box, cfar is refitted to the solution after each step
!+
!----------------------------------------------------------------
subroutine newton_solve(b, ierr)
 type(box_t), intent(inout) :: b
 integer, intent(out) :: ierr
 integer, parameter :: maxnewton = 20
 real(dp), allocatable :: res(:,:,:), diag(:,:,:), du(:,:,:)
 real(dp) :: rnorm, rnorm0
 integer :: it, m

 m = 2*b%nh
 allocate(res(0:m, 0:m, 0:m), diag(0:m, 0:m, 0:m), du(0:m, 0:m, 0:m))
 ierr = 0
 rnorm0 = -1._dp
 do it = 1, maxnewton
    call residual(b, res, diag, rnorm)
    if (rnorm0 < 0._dp) rnorm0 = max(rnorm, tiny(rnorm))
    if (rnorm < 1.e-11_dp .or. rnorm < 1.e-10_dp*rnorm0) return
    call cg_solve(b, res, diag, du, ierr)
    if (ierr /= 0) return
    b%u = b%u + du
 enddo

end subroutine newton_solve

!----------------------------------------------------------------
!+
!  Residual F(u) - tau = Laplacian(u) + beta (1 + alpha (1 + u))^-7 - tau
!  at free nodes (zero at fixed ones), the diagonal of the operator -J of the
!  linearised equation and the max norm of the residual
!+
!----------------------------------------------------------------
subroutine residual(b, res, diag, rnorm)
 type(box_t), intent(in) :: b
 real(dp), intent(out) :: res(0:, 0:, 0:), diag(0:, 0:, 0:), rnorm
 real(dp) :: h2
 integer :: i, j, k, m

 m = 2*b%nh
 h2 = b%h**2
 res = 0._dp
 diag = 1._dp
 !$omp parallel do default(shared) collapse(2) private(i, j, k)
 do k = 1, m - 1
    do j = 1, m - 1
       do i = 1, m - 1
          if (b%fixed(i, j, k)) cycle
          res(i, j, k) = lap(b%u, i, j, k, h2) + source(b, i, j, k) - b%tau(i, j, k)
          ! d(source)/du = -7 alpha beta (1 + alpha (1 + u))^-8
          diag(i, j, k) = 6._dp/h2 + 7._dp*b%alp(i, j, k)*source(b, i, j, k) &
                          /(1._dp + b%alp(i, j, k)*(1._dp + b%u(i, j, k)))
       enddo
    enddo
 enddo
 !$omp end parallel do
 rnorm = maxval(abs(res))

end subroutine residual

pure real(dp) function lap(f, i, j, k, h2)
 real(dp), intent(in) :: f(0:, 0:, 0:), h2
 integer, intent(in) :: i, j, k

 lap = (f(i+1, j, k) + f(i-1, j, k) + f(i, j+1, k) + f(i, j-1, k) + f(i, j, k+1) + f(i, j, k-1) &
        - 6._dp*f(i, j, k))/h2

end function lap

!----------------------------------------------------------------
!+
!  Solve -J du = F for the Newton correction du (zero at fixed nodes)
!  by Jacobi-preconditioned conjugate gradients, where
!  -J du = -Laplacian(du) + diag_V du is symmetric positive definite
!+
!----------------------------------------------------------------
subroutine cg_solve(b, rhs, diag, x, ierr)
 type(box_t), intent(in) :: b
 real(dp), intent(in) :: rhs(0:, 0:, 0:), diag(0:, 0:, 0:)
 real(dp), intent(out) :: x(0:, 0:, 0:)
 integer, intent(out) :: ierr
 real(dp), allocatable :: r(:,:,:), z(:,:,:), p(:,:,:), ap(:,:,:)
 real(dp) :: rz, rz_new, alpha, rnorm0, h2
 integer :: it, m, maxit

 m = 2*b%nh
 h2 = b%h**2
 maxit = 20*m
 allocate(r, source=rhs)
 allocate(z(0:m, 0:m, 0:m), p(0:m, 0:m, 0:m), ap(0:m, 0:m, 0:m))
 x = 0._dp
 z = r/diag
 p = z
 rz = dot(r, z)
 rnorm0 = sqrt(dot(r, r))
 ierr = 0
 if (rnorm0 <= 0._dp) return
 do it = 1, maxit
    call apply_op(b, diag, h2, p, ap)
    alpha = rz/dot(p, ap)
    call axpy(alpha, p, x)
    call axpy(-alpha, ap, r)
    if (sqrt(dot(r, r)) < 1.e-10_dp*rnorm0) return
    call precondition(r, diag, z)
    rz_new = dot(r, z)
    call xpay(z, rz_new/rz, p)
    rz = rz_new
 enddo
 ierr = 3

end subroutine cg_solve

!----------------------------------------------------------------
!+
!  Vector operations of the conjugate-gradient solver, in parallel:
!  dot product, y = y + a x, y = x + a y and z = r/diag
!+
!----------------------------------------------------------------
real(dp) function dot(x, y) result(s)
 real(dp), intent(in) :: x(0:, 0:, 0:), y(0:, 0:, 0:)
 integer :: k

 s = 0._dp
 !$omp parallel do default(shared) private(k) reduction(+:s)
 do k = 0, ubound(x, 3)
    s = s + sum(x(:, :, k)*y(:, :, k))
 enddo
 !$omp end parallel do

end function dot

subroutine axpy(a, x, y)
 real(dp), intent(in) :: a, x(0:, 0:, 0:)
 real(dp), intent(inout) :: y(0:, 0:, 0:)
 integer :: k

 !$omp parallel do default(shared) private(k)
 do k = 0, ubound(x, 3)
    y(:, :, k) = y(:, :, k) + a*x(:, :, k)
 enddo
 !$omp end parallel do

end subroutine axpy

subroutine xpay(x, a, y)
 real(dp), intent(in) :: a, x(0:, 0:, 0:)
 real(dp), intent(inout) :: y(0:, 0:, 0:)
 integer :: k

 !$omp parallel do default(shared) private(k)
 do k = 0, ubound(x, 3)
    y(:, :, k) = x(:, :, k) + a*y(:, :, k)
 enddo
 !$omp end parallel do

end subroutine xpay

subroutine precondition(r, diag, z)
 real(dp), intent(in) :: r(0:, 0:, 0:), diag(0:, 0:, 0:)
 real(dp), intent(out) :: z(0:, 0:, 0:)
 integer :: k

 !$omp parallel do default(shared) private(k)
 do k = 0, ubound(r, 3)
    z(:, :, k) = r(:, :, k)/diag(:, :, k)
 enddo
 !$omp end parallel do

end subroutine precondition

!----------------------------------------------------------------
!+
!  ap = -J p = -Laplacian(p) + (diag - 6/h^2) p at free nodes (zero at
!  fixed nodes, where p is zero too)
!+
!----------------------------------------------------------------
subroutine apply_op(b, diag, h2, p, ap)
 type(box_t), intent(in) :: b
 real(dp), intent(in) :: diag(0:, 0:, 0:), h2, p(0:, 0:, 0:)
 real(dp), intent(out) :: ap(0:, 0:, 0:)
 integer :: i, j, k, m

 m = 2*b%nh
 ap = 0._dp
 !$omp parallel do default(shared) collapse(2) private(i, j, k)
 do k = 1, m - 1
    do j = 1, m - 1
       do i = 1, m - 1
          if (b%fixed(i, j, k)) cycle
          ap(i, j, k) = -lap(p, i, j, k, h2) + (diag(i, j, k) - 6._dp/h2)*p(i, j, k)
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine apply_op

!----------------------------------------------------------------
!+
!  Tricubic Lagrange interpolation of u from a box at a point inside it
!+
!----------------------------------------------------------------
real(dp) function box_interp(b, x) result(val)
 type(box_t), intent(in) :: b
 real(dp), intent(in) :: x(3)
 real(dp) :: wx(4), wy(4), wz(4)
 integer :: i0(3), i, j, k

 call cubic_stencil(b, x(1), i0(1), wx)
 call cubic_stencil(b, x(2), i0(2), wy)
 call cubic_stencil(b, x(3), i0(3), wz)
 val = 0._dp
 do k = 1, 4
    do j = 1, 4
       do i = 1, 4
          val = val + wx(i)*wy(j)*wz(k)*b%u(i0(1)+i-1, i0(2)+j-1, i0(3)+k-1)
       enddo
    enddo
 enddo

end function box_interp

!----------------------------------------------------------------
!+
!  First node i0 and the weights of the 4-point Lagrange stencil about
!  coordinate x on a box (shifted inwards at the faces)
!+
!----------------------------------------------------------------
pure subroutine cubic_stencil(b, x, i0, w)
 type(box_t), intent(in) :: b
 real(dp), intent(in) :: x
 integer, intent(out) :: i0
 real(dp), intent(out) :: w(4)
 real(dp) :: s, t(4)
 integer :: a, c

 s = (x + b%w)/b%h
 i0 = min(max(floor(s) - 1, 0), 2*b%nh - 3)
 t = [(real(i0 + a - 1, dp), a = 1, 4)]
 do a = 1, 4
    w(a) = 1._dp
    do c = 1, 4
       if (c /= a) w(a) = w(a)*(s - t(c))/(t(a) - t(c))
    enddo
 enddo

end subroutine cubic_stencil

!----------------------------------------------------------------
!+
!  u at a point, from the finest box containing it (cfar/r outside)
!+
!----------------------------------------------------------------
real(dp) function u_at(x)
 real(dp), intent(in) :: x(3)
 integer :: k

 do k = size(boxes), 1, -1
    if (all(abs(x) <= boxes(k)%w)) then
       u_at = box_interp(boxes(k), x)
       return
    endif
 enddo
 u_at = cfar/max(norm2(x), tiny(1._dp))

end function u_at

!----------------------------------------------------------------
!+
!  Conformal factor psi and Bowen-York curvature Abar_ij at a point, so
!  that gamma_ij = psi^4 delta_ij and K_ij = psi^-2 Abar_ij
!+
!----------------------------------------------------------------
subroutine puncture_adm_at(x, psi, aij)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: psi, aij(3, 3)
 real(dp) :: s

 call singular_part(x, s)
 psi = 1._dp + s + u_at(x)
 call bowen_york(x, aij)

end subroutine puncture_adm_at

!----------------------------------------------------------------
!+
!  Mass of puncture a at its own asymptotic end,
!  M_a = m_a (1 + u_a + sum_b m_b/(2 d_ab))
!+
!----------------------------------------------------------------
real(dp) function puncture_mass_at_end(a) result(ma)
 integer, intent(in) :: a
 real(dp) :: s
 integer :: b

 s = 0._dp
 do b = 1, npunc
    if (b /= a) s = s + mbare(b)/(2._dp*norm2(xp(:, a) - xp(:, b)))
 enddo
 ma = mbare(a)*(1._dp + u_at(xp(:, a)) + s)

end function puncture_mass_at_end

!----------------------------------------------------------------
!+
!  Bare mass of puncture a, and the total ADM mass sum_a m_a + 2 cfar
!  (from psi = 1 + (sum_a m_a + 2 cfar)/(2r) far away)
!+
!----------------------------------------------------------------
real(dp) function puncture_bare_mass(a)
 integer, intent(in) :: a

 puncture_bare_mass = mbare(a)

end function puncture_bare_mass

real(dp) function puncture_adm_mass()

 puncture_adm_mass = sum(mbare(1:npunc)) + 2._dp*cfar

end function puncture_adm_mass

!----------------------------------------------------------------
!+
!  Tangential momentum of each hole of a quasi-circular binary of masses
!  m1, m2 at coordinate separation d (2PN, ADM-TT gauge)
!+
!----------------------------------------------------------------
pure real(dp) function pn_circular_momentum(m1, m2, d) result(p)
 real(dp), intent(in) :: m1, m2, d
 real(dp) :: mt, mu, nu, x

 mt = m1 + m2
 mu = m1*m2/mt
 nu = mu/mt
 x = mt/d
 p = mu*sqrt(x)*(1._dp + 2._dp*x + (42._dp - 43._dp*nu)/16._dp*x**2)

end function pn_circular_momentum

end module puncture_data
