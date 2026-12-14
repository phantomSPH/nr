!--------------------------------------------------------------------------!
! NR code — centred finite-difference operators on the mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module fd_operators
!
! Finite-difference first and second derivatives in x, y, z of order 2,
! 4 or 6 (selected at runtime via nr_options%fd_order), from stencil
! weight tables applied over slabs of nodes (unit-stride loops in x):
! centred first and second derivatives, mixed derivatives as products of
! first-derivative stencils, and lopsided first derivatives for upwinded
! advection terms.
!
! :References: Fornberg (1988), Math. Comp. 51, 699 (stencil weights);
!              Husa et al. (2008), PRD 77, 044037 (sixth-order moving punctures)
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order (via module nr_options)
!
! :Dependencies: kinds, mesh_base, nr_options
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use nr_options, only: fd_order
 implicit none

 private

 public :: fd_ddx, fd_ddy, fd_ddz
 public :: fd_d2dx2, fd_d2dy2, fd_d2dz2
 public :: fd_d2dxdy, fd_d2dxdz, fd_d2dydz
 public :: fd_hessian
 public :: fd_active_order
 public :: fd_stencil_d1, fd_stencil_d2, fd_stencil_lopsided
 public :: fd_slab, fd_slab_mixed

 ! largest stencil half-width of the weight tables
 integer, parameter, public :: fd_rmax = 4

contains

!----------------------------------------------------------------
!+
!  Centred first derivative of order 2, 4 or 6 for unit spacing: the
!  derivative is sum_m w(m) f(m) / den, with integer weights w(-4:4) (so
!  that the stencil is exact on constants)
!+
!----------------------------------------------------------------
pure subroutine fd_stencil_d1(order, w, den)
 integer, intent(in) :: order
 real(dp), intent(out) :: w(-fd_rmax:fd_rmax), den

 w = 0._dp
 select case(order)
 case(2)
    w(-1:1) = [-1._dp, 0._dp, 1._dp]
    den = 2._dp
 case(6)
    w(-3:3) = [-1._dp, 9._dp, -45._dp, 0._dp, 45._dp, -9._dp, 1._dp]
    den = 60._dp
 case default
    w(-2:2) = [1._dp, -8._dp, 0._dp, 8._dp, -1._dp]
    den = 12._dp
 end select

end subroutine fd_stencil_d1

!----------------------------------------------------------------
!+
!  Centred second derivative of order 2, 4 or 6 for unit spacing:
!  sum_m w(m) f(m) / den with integer weights w(-4:4)
!+
!----------------------------------------------------------------
pure subroutine fd_stencil_d2(order, w, den)
 integer, intent(in) :: order
 real(dp), intent(out) :: w(-fd_rmax:fd_rmax), den

 w = 0._dp
 select case(order)
 case(2)
    w(-1:1) = [1._dp, -2._dp, 1._dp]
    den = 1._dp
 case(6)
    w(-3:3) = [2._dp, -27._dp, 270._dp, -490._dp, 270._dp, -27._dp, 2._dp]
    den = 180._dp
 case default
    w(-2:2) = [-1._dp, 16._dp, -30._dp, 16._dp, -1._dp]
    den = 12._dp
 end select

end subroutine fd_stencil_d2

!----------------------------------------------------------------
!+
!  Lopsided first derivative of order 2, 4 or 6 leaning towards +x (for
!  an advection speed b >= 0), for unit spacing: sum_m w(m) f(m) / den
!  with integer weights w(-4:4); the stencil for b < 0 is -w(-m)
!+
!----------------------------------------------------------------
pure subroutine fd_stencil_lopsided(order, w, den)
 integer, intent(in) :: order
 real(dp), intent(out) :: w(-fd_rmax:fd_rmax), den

 w = 0._dp
 select case(order)
 case(2)
    w(0:2) = [-3._dp, 4._dp, -1._dp]
    den = 2._dp
 case(6)
    w(-2:4) = [2._dp, -24._dp, -35._dp, 80._dp, -30._dp, 8._dp, -1._dp]
    den = 60._dp
 case default
    w(-1:3) = [-3._dp, -10._dp, 18._dp, -6._dp, 1._dp]
    den = 12._dp
 end select

end subroutine fd_stencil_lopsided

!----------------------------------------------------------------
!+
!  The stencil w(-4:4) along direction d (1=x, 2=y, 3=z) applied to
!  field iv of u(lo:,lo:,lo:,:) at the nodes ia..ib, ja..jb, ka..kb:
!  out(i,j,k) = scale sum_m w(m) u(node + m e_d). Zero weights are
!  skipped, so only the nodes the stencil uses must exist
!+
!----------------------------------------------------------------
pure subroutine fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, d, w, scale, out)
 integer, intent(in) :: lo, ia, ib, ja, jb, ka, kb, iv, d
 real(dp), intent(in) :: u(lo:, lo:, lo:, :), w(-fd_rmax:fd_rmax), scale
 real(dp), intent(out) :: out(ia:ib, ja:jb, ka:kb)
 integer :: m, s(3)

 out = 0._dp
 do m = -fd_rmax, fd_rmax
    if (w(m) == 0._dp) cycle
    s = 0
    s(d) = m
    call add_shifted(u, lo, ia, ib, ja, jb, ka, kb, iv, s, w(m), out)
 enddo
 out = scale*out

end subroutine fd_slab

!----------------------------------------------------------------
!+
!  Mixed second difference along directions a /= b with the first-
!  derivative stencil w(-4:4) in each, at the nodes ia..ib, ja..jb,
!  ka..kb: out = scale sum_ma sum_mb w(ma) w(mb) u(node + ma e_a + mb e_b)
!+
!----------------------------------------------------------------
pure subroutine fd_slab_mixed(u, lo, ia, ib, ja, jb, ka, kb, iv, a, b, w, scale, out)
 integer, intent(in) :: lo, ia, ib, ja, jb, ka, kb, iv, a, b
 real(dp), intent(in) :: u(lo:, lo:, lo:, :), w(-fd_rmax:fd_rmax), scale
 real(dp), intent(out) :: out(ia:ib, ja:jb, ka:kb)
 integer :: ma, mb, s(3)

 out = 0._dp
 do mb = -fd_rmax, fd_rmax
    if (w(mb) == 0._dp) cycle
    do ma = -fd_rmax, fd_rmax
       if (w(ma) == 0._dp) cycle
       s = 0
       s(a) = ma
       s(b) = mb
       call add_shifted(u, lo, ia, ib, ja, jb, ka, kb, iv, s, w(ma)*w(mb), out)
    enddo
 enddo
 out = scale*out

end subroutine fd_slab_mixed

!----------------------------------------------------------------
!+
!  out(i,j,k) += c u(i+s(1), j+s(2), k+s(3), iv) over the slab
!+
!----------------------------------------------------------------
pure subroutine add_shifted(u, lo, ia, ib, ja, jb, ka, kb, iv, s, c, out)
 integer, intent(in) :: lo, ia, ib, ja, jb, ka, kb, iv, s(3)
 real(dp), intent(in) :: u(lo:, lo:, lo:, :), c
 real(dp), intent(inout) :: out(ia:ib, ja:jb, ka:kb)
 integer :: i, j, k

 do k = ka, kb
    do j = ja, jb
       do i = ia, ib
          out(i, j, k) = out(i, j, k) + c*u(i+s(1), j+s(2), k+s(3), iv)
       enddo
    enddo
 enddo

end subroutine add_shifted

!----------------------------------------------------------------
!+
!  Return the finite-difference order in use (2, 4 or 6)
!+
!----------------------------------------------------------------
integer function fd_active_order(order)
 integer, intent(in), optional :: order

 if (present(order)) then
    fd_active_order = order
 else
    fd_active_order = fd_order
 endif
 if (fd_active_order /= 2 .and. fd_active_order /= 4 .and. fd_active_order /= 6) fd_active_order = 4

end function fd_active_order

!----------------------------------------------------------------
!+
!  Abort if nghost is too small for the centred stencils of the active
!  order (half-width order/2)
!+
!----------------------------------------------------------------
subroutine fd_require_ghost_width(self, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in), optional :: order
 integer :: nord, need

 nord = fd_active_order(order)
 need = nord / 2
 if (self%nghost < need) then
    write(*,'(a,i0,a,i0,a,i0,a)') &
         ' ERROR: mesh nghost=', self%nghost, ' is too small for fd_order=', nord, &
         ' (need nghost >= ', need, ')'
    stop 1
 endif

end subroutine fd_require_ghost_width

!----------------------------------------------------------------
!+
!  Derivative of field ivar on the interior nodes: the first derivative
!  along a if b = 0, the second derivative along a if b = a, and the
!  mixed derivative along a and b otherwise
!+
!----------------------------------------------------------------
subroutine fd_mesh_deriv(self, ivar, a, b, df, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar, a, b
 real(dp), allocatable, intent(out) :: df(:,:,:)
 integer, intent(in), optional :: order
 real(dp) :: w(-fd_rmax:fd_rmax), h(3), den, scale
 integer :: k, imin, imax, jmin, jmax, kmin, kmax, nord, lo

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 allocate(df(imin:imax, jmin:jmax, kmin:kmax))
 nord = fd_active_order(order)
 h = [self%dx, self%dy, self%dz]
 lo = lbound(self%u, 1)
 if (b == 0) then
    call fd_stencil_d1(nord, w, den)
    scale = 1._dp/(den*h(a))
 elseif (b == a) then
    call fd_stencil_d2(nord, w, den)
    scale = 1._dp/(den*h(a)**2)
 else
    call fd_stencil_d1(nord, w, den)
    scale = 1._dp/(den**2*h(a)*h(b))
 endif
 ! one slab per plane k, in parallel
 !$omp parallel do default(shared) private(k)
 do k = kmin, kmax
    if (b == 0 .or. b == a) then
       call fd_slab(self%u, lo, imin, imax, jmin, jmax, k, k, ivar, a, w, scale, df(:, :, k))
    else
       call fd_slab_mixed(self%u, lo, imin, imax, jmin, jmax, k, k, ivar, a, b, w, scale, df(:, :, k))
    endif
 enddo
 !$omp end parallel do

end subroutine fd_mesh_deriv

!----------------------------------------------------------------
!+
!  First partial derivatives on the interior nodes
!+
!----------------------------------------------------------------
subroutine fd_ddx(self, ivar, dfdx, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdx(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 1, 0, dfdx, order)

end subroutine fd_ddx

subroutine fd_ddy(self, ivar, dfdy, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdy(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 2, 0, dfdy, order)

end subroutine fd_ddy

subroutine fd_ddz(self, ivar, dfdz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdz(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 3, 0, dfdz, order)

end subroutine fd_ddz

!----------------------------------------------------------------
!+
!  Second partial derivatives on the interior nodes
!+
!----------------------------------------------------------------
subroutine fd_d2dx2(self, ivar, d2fdx2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdx2(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 1, 1, d2fdx2, order)

end subroutine fd_d2dx2

subroutine fd_d2dy2(self, ivar, d2fdy2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdy2(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 2, 2, d2fdy2, order)

end subroutine fd_d2dy2

subroutine fd_d2dz2(self, ivar, d2fdz2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdz2(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 3, 3, d2fdz2, order)

end subroutine fd_d2dz2

!----------------------------------------------------------------
!+
!  Mixed second partial derivatives on the interior nodes
!+
!----------------------------------------------------------------
subroutine fd_d2dxdy(self, ivar, d2fdxdy, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdxdy(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 1, 2, d2fdxdy, order)

end subroutine fd_d2dxdy

subroutine fd_d2dxdz(self, ivar, d2fdxdz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdxdz(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 1, 3, d2fdxdz, order)

end subroutine fd_d2dxdz

subroutine fd_d2dydz(self, ivar, d2fdydz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdydz(:,:,:)
 integer, intent(in), optional :: order

 call fd_mesh_deriv(self, ivar, 2, 3, d2fdydz, order)

end subroutine fd_d2dydz

!----------------------------------------------------------------
!+
!  Full (symmetric) Hessian d^2 f / dx^a dx^b on interior cells,
!  stored as d2f(i,j,k,a,b)
!+
!----------------------------------------------------------------
subroutine fd_hessian(self, ivar, d2f)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), intent(inout) :: d2f(:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:)
 integer :: a, b

 do a = 1, 3
    do b = a, 3
       call fd_mesh_deriv(self, ivar, a, b, dvar)
       d2f(:, :, :, a, b) = dvar
       d2f(:, :, :, b, a) = dvar
    enddo
 enddo

end subroutine fd_hessian

end module fd_operators
