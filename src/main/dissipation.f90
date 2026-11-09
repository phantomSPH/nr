!--------------------------------------------------------------------------!
! NR code — Kreiss-Oliger dissipation operator
!--------------------------------------------------------------------------!
module dissipation
!
! Kreiss-Oliger dissipation matched to the finite-difference order, with a
! dimensionless strength eps (Kreiss & Oliger 1973; as in the Einstein
! Toolkit Dissipation thorn). Per direction, with grid spacing h:
!
!   fd_order = 2:  Q u = -(eps / 16) h^3 d^4 u / dx^4    (5-point stencil)
!   fd_order = 4:  Q u = +(eps / 64) h^5 d^6 u / dx^6    (7-point stencil)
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
 use fd_operators, only: fd_active_order
 implicit none

 private

 public :: dissipation_ko_rate, ko_1d

contains

!----------------------------------------------------------------
!+
!  Kreiss-Oliger term along one direction from the 2r+1 points
!  u(-r:r) about the cell, for r = 2 or 3
!+
!----------------------------------------------------------------
pure real(dp) function ko_1d(u, r, h)
 integer, intent(in) :: r
 real(dp), intent(in) :: u(-3:3), h

 if (r == 2) then
    ko_1d = -(u(-2) - 4._dp*u(-1) + 6._dp*u(0) - 4._dp*u(1) + u(2)) / (16._dp * h)
 else
    ko_1d = (u(-3) - 6._dp*u(-2) + 15._dp*u(-1) - 20._dp*u(0) &
             + 15._dp*u(1) - 6._dp*u(2) + u(3)) / (64._dp * h)
 endif

end function ko_1d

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
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, r, l
 real(dp) :: sigma, ux(-3:3), uy(-3:3), uz(-3:3)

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

 ux = 0._dp
 uy = 0._dp
 uz = 0._dp
 !$omp parallel do default(shared) private(i, j, k, l) firstprivate(ux, uy, uz)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          do l = -r, r
             ux(l) = self%u(i + l, j, k, ivar)
             uy(l) = self%u(i, j + l, k, ivar)
             uz(l) = self%u(i, j, k + l, ivar)
          enddo
          rate(i, j, k) = sigma * (ko_1d(ux, r, self%dx) + ko_1d(uy, r, self%dy) + ko_1d(uz, r, self%dz))
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine dissipation_ko_rate

end module dissipation
