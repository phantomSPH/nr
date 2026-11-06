!--------------------------------------------------------------------------!
! NR code — Kreiss-Oliger dissipation operator
!--------------------------------------------------------------------------!
module dissipation
!
! Kreiss-Oliger dissipation: rate = -eps_diss * (u_xxxx + u_yyyy + u_zzzz).
! Uses a centred fourth-derivative stencil on interior cells.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: eps_diss (via module nr_options)
!
! :Dependencies: kinds, mesh_base, nr_options
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use nr_options, only: eps_diss
 implicit none

 private

 public :: dissipation_ko_rate

contains

!----------------------------------------------------------------
!+
!  Fourth derivative in x at (i,j,k) using a 5-point stencil
!+
!----------------------------------------------------------------
pure function fd4dx4_1d(uim2, uim1, ui, uip1, uip2, dx)
 real(dp), intent(in) :: uim2, uim1, ui, uip1, uip2, dx
 real(dp) :: fd4dx4_1d
 real(dp) :: idx4

 idx4 = 1._dp / (dx*dx*dx*dx)
 fd4dx4_1d = (uim2 - 4._dp*uim1 + 6._dp*ui - 4._dp*uip1 + uip2) * idx4

end function fd4dx4_1d

!----------------------------------------------------------------
!+
!  Kreiss-Oliger dissipation rate for one field component
!+
!----------------------------------------------------------------
subroutine dissipation_ko_rate(self, ivar, rate, eps)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: rate(:,:,:)
 real(dp), intent(in), optional :: eps
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: sigma

 ! KO uses a 5-point fourth-derivative stencil (i±2), same ghost requirement as fd_order=4
 if (self%nghost < 2) then
    write(*,'(a,i0,a)') ' ERROR: mesh nghost=', self%nghost, &
         ' is too small for Kreiss-Oliger dissipation (need nghost >= 2)'
    stop 1
 endif

 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(rate)) deallocate(rate)
 allocate(rate(imin:imax, jmin:jmax, kmin:kmax))
 rate = 0._dp

 if (present(eps)) then
    sigma = eps
 else
    sigma = eps_diss
 endif

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          rate(i, j, k) = -sigma * &
               (fd4dx4_1d(self%u(i - 2, j, k, ivar), self%u(i - 1, j, k, ivar), &
                self%u(i, j, k, ivar), self%u(i + 1, j, k, ivar), self%u(i + 2, j, k, ivar), &
                self%dx) &
               + fd4dx4_1d(self%u(i, j - 2, k, ivar), self%u(i, j - 1, k, ivar), &
                self%u(i, j, k, ivar), self%u(i, j + 1, k, ivar), self%u(i, j + 2, k, ivar), &
                self%dy) &
               + fd4dx4_1d(self%u(i, j, k - 2, ivar), self%u(i, j, k - 1, ivar), &
                self%u(i, j, k, ivar), self%u(i, j, k + 1, ivar), self%u(i, j, k + 2, ivar), &
                self%dz))
       enddo
    enddo
 enddo

end subroutine dissipation_ko_rate

end module dissipation
