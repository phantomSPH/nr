!--------------------------------------------------------------------------!
! NR code — Kreiss-Oliger dissipation operator
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module dissipation
!
! Kreiss-Oliger dissipation matched to the finite-difference order, with a
! dimensionless strength eps (Kreiss & Oliger 1973; as in the Einstein
! Toolkit Dissipation thorn). Per direction, with grid spacing h:
!
!   fd_order = 2:  Q u = -(eps / 16) h^3 d^4 u / dx^4    (5-point stencil)
!   fd_order = 4:  Q u = +(eps / 64) h^5 d^6 u / dx^6    (7-point stencil)
!   fd_order = 6:  Q u = -(eps / 256) h^7 d^8 u / dx^8   (9-point stencil)
!
! so the operator is O(h^(2r-1)) with 2r = fd_order + 2 and does not spoil the
! order of convergence. A Fourier mode exp(i k x) is damped at the rate
! (eps / h) sin^(2r)(k h / 2), which is eps/h at the grid scale and
! independent of the resolution in grid units.
!
! :References: Kreiss & Oliger (1973), GARP Publication Series 10
!
! :Owner: NR developers
!
! :Runtime parameters: eps_diss, fd_order (via module nr_options)
!
! :Dependencies: kinds, mesh_base, nr_options, fd_operators
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use nr_options, only: eps_diss
 use fd_operators, only: fd_active_order, fd_rmax, fd_slab
 implicit none

 private

 public :: dissipation_ko_rate, ko_stencil

contains

!----------------------------------------------------------------
!+
!  Kreiss-Oliger term along one direction for unit spacing,
!  (-1)^(r+1) D^(2r)/2^(2r) with r = 2, 3 or 4 (fd_order/2 + 1), as
!  sum_m w(m) f(m) / den with integer weights w(-4:4)
!+
!----------------------------------------------------------------
pure subroutine ko_stencil(r, w, den)
 integer, intent(in) :: r
 real(dp), intent(out) :: w(-fd_rmax:fd_rmax), den

 w = 0._dp
 select case(r)
 case(2)
    w(-2:2) = -[1._dp, -4._dp, 6._dp, -4._dp, 1._dp]
    den = 16._dp
 case(4)
    w(-4:4) = -[1._dp, -8._dp, 28._dp, -56._dp, 70._dp, -56._dp, 28._dp, -8._dp, 1._dp]
    den = 256._dp
 case default
    w(-3:3) = [1._dp, -6._dp, 15._dp, -20._dp, 15._dp, -6._dp, 1._dp]
    den = 64._dp
 end select

end subroutine ko_stencil

!----------------------------------------------------------------
!+
!  Kreiss-Oliger dissipation rate for one field component
!+
!----------------------------------------------------------------
subroutine dissipation_ko_rate(self, ivar, rate, eps, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: rate(:,:,:)
 real(dp), intent(in), optional :: eps
 integer, intent(in), optional :: order
 integer :: k, imin, imax, jmin, jmax, kmin, kmax, r, d, lo
 real(dp) :: sigma, w(-fd_rmax:fd_rmax), h(3), den
 real(dp), allocatable :: tmp(:,:)

 ! stencil half-width r = fd_order/2 + 1
 r = fd_active_order(order) / 2 + 1
 if (self%nghost < r) then
    write(*,'(a,i0,a,i0,a)') ' ERROR: mesh nghost=', self%nghost, &
         ' is too small for Kreiss-Oliger dissipation (need nghost >= ', r, ')'
    stop 1
 endif

 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(rate)) deallocate(rate)
 allocate(rate(imin:imax, jmin:jmax, kmin:kmax))

 if (present(eps)) then
    sigma = eps
 else
    sigma = eps_diss
 endif

 call ko_stencil(r, w, den)
 h = [self%dx, self%dy, self%dz]
 lo = lbound(self%u, 1)
 !$omp parallel default(shared) private(k, d, tmp)
 allocate(tmp(imin:imax, jmin:jmax))
 !$omp do
 do k = kmin, kmax
    rate(:, :, k) = 0._dp
    do d = 1, 3
       call fd_slab(self%u, lo, imin, imax, jmin, jmax, k, k, ivar, d, w, sigma/(den*h(d)), tmp)
       rate(:, :, k) = rate(:, :, k) + tmp
    enddo
 enddo
 !$omp end do
 deallocate(tmp)
 !$omp end parallel

end subroutine dissipation_ko_rate

end module dissipation
