!--------------------------------------------------------------------------!
! NR code — centred finite-difference operators on the mesh
!--------------------------------------------------------------------------!
module fd_operators
!
! Centred finite-difference first and second derivatives in x, y, z.
! Order is selected at runtime via nr_options%fd_order (2 or 4).
!
! :References: None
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

contains

!----------------------------------------------------------------
!+
!  Return the finite-difference order in use (2 or 4)
!+
!----------------------------------------------------------------
 integer function fd_active_order(order)
 integer, intent(in), optional :: order

 if (present(order)) then
    fd_active_order = order
 else
    fd_active_order = fd_order
 endif
 if (fd_active_order /= 2 .and. fd_active_order /= 4) fd_active_order = 4

end function fd_active_order

!----------------------------------------------------------------
!+
!  Abort if nghost is too small for the active FD stencil width
!+
!  4th-order centred stencils at i=1 need u(i-2), so nghost >= 2;
!  2nd-order stencils need nghost >= 1.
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
!  First partial derivative in x on interior cells
!+
!----------------------------------------------------------------
subroutine fd_ddx(self, ivar, dfdx, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdx(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dx

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(dfdx)) deallocate(dfdx)
 allocate(dfdx(imin:imax, jmin:jmax, kmin:kmax))
 dfdx = 0._dp

 nord = fd_active_order(order)
 dx = self%dx

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdx(i, j, k) = (self%u(i + 1, j, k, ivar) - self%u(i - 1, j, k, ivar)) &
                  / (2._dp * dx)
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdx(i, j, k) = (-self%u(i + 2, j, k, ivar) + 8._dp*self%u(i + 1, j, k, ivar) &
                  - 8._dp*self%u(i - 1, j, k, ivar) + self%u(i - 2, j, k, ivar)) &
                  / (12._dp * dx)
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_ddx

!----------------------------------------------------------------
!+
!  First partial derivative in y on interior cells
!+
!----------------------------------------------------------------
subroutine fd_ddy(self, ivar, dfdy, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdy(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dy

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(dfdy)) deallocate(dfdy)
 allocate(dfdy(imin:imax, jmin:jmax, kmin:kmax))
 dfdy = 0._dp

 nord = fd_active_order(order)
 dy = self%dy

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdy(i, j, k) = (self%u(i, j + 1, k, ivar) - self%u(i, j - 1, k, ivar)) &
                  / (2._dp * dy)
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdy(i, j, k) = (-self%u(i, j + 2, k, ivar) + 8._dp*self%u(i, j + 1, k, ivar) &
                  - 8._dp*self%u(i, j - 1, k, ivar) + self%u(i, j - 2, k, ivar)) &
                  / (12._dp * dy)
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_ddy

!----------------------------------------------------------------
!+
!  First partial derivative in z on interior cells
!+
!----------------------------------------------------------------
subroutine fd_ddz(self, ivar, dfdz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: dfdz(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dz

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(dfdz)) deallocate(dfdz)
 allocate(dfdz(imin:imax, jmin:jmax, kmin:kmax))
 dfdz = 0._dp

 nord = fd_active_order(order)
 dz = self%dz

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdz(i, j, k) = (self%u(i, j, k + 1, ivar) - self%u(i, j, k - 1, ivar)) &
                  / (2._dp * dz)
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dfdz(i, j, k) = (-self%u(i, j, k + 2, ivar) + 8._dp*self%u(i, j, k + 1, ivar) &
                  - 8._dp*self%u(i, j, k - 1, ivar) + self%u(i, j, k - 2, ivar)) &
                  / (12._dp * dz)
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_ddz

!----------------------------------------------------------------
!+
!  Second partial derivative in x on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dx2(self, ivar, d2fdx2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdx2(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dx, idx2

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdx2)) deallocate(d2fdx2)
 allocate(d2fdx2(imin:imax, jmin:jmax, kmin:kmax))
 d2fdx2 = 0._dp

 nord = fd_active_order(order)
 dx = self%dx
 idx2 = 1._dp / (dx*dx)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdx2(i, j, k) = (self%u(i + 1, j, k, ivar) - 2._dp*self%u(i, j, k, ivar) &
                  + self%u(i - 1, j, k, ivar)) * idx2
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdx2(i, j, k) = (-self%u(i + 2, j, k, ivar) + 16._dp*self%u(i + 1, j, k, ivar) &
                  - 30._dp*self%u(i, j, k, ivar) + 16._dp*self%u(i - 1, j, k, ivar) &
                  - self%u(i - 2, j, k, ivar)) * idx2 / 12._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_d2dx2

!----------------------------------------------------------------
!+
!  Second partial derivative in y on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dy2(self, ivar, d2fdy2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdy2(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dy, idy2

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdy2)) deallocate(d2fdy2)
 allocate(d2fdy2(imin:imax, jmin:jmax, kmin:kmax))
 d2fdy2 = 0._dp

 nord = fd_active_order(order)
 dy = self%dy
 idy2 = 1._dp / (dy*dy)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdy2(i, j, k) = (self%u(i, j + 1, k, ivar) - 2._dp*self%u(i, j, k, ivar) &
                  + self%u(i, j - 1, k, ivar)) * idy2
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdy2(i, j, k) = (-self%u(i, j + 2, k, ivar) + 16._dp*self%u(i, j + 1, k, ivar) &
                  - 30._dp*self%u(i, j, k, ivar) + 16._dp*self%u(i, j - 1, k, ivar) &
                  - self%u(i, j - 2, k, ivar)) * idy2 / 12._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_d2dy2

!----------------------------------------------------------------
!+
!  Second partial derivative in z on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dz2(self, ivar, d2fdz2, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdz2(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dz, idz2

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdz2)) deallocate(d2fdz2)
 allocate(d2fdz2(imin:imax, jmin:jmax, kmin:kmax))
 d2fdz2 = 0._dp

 nord = fd_active_order(order)
 dz = self%dz
 idz2 = 1._dp / (dz*dz)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdz2(i, j, k) = (self%u(i, j, k + 1, ivar) - 2._dp*self%u(i, j, k, ivar) &
                  + self%u(i, j, k - 1, ivar)) * idz2
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdz2(i, j, k) = (-self%u(i, j, k + 2, ivar) + 16._dp*self%u(i, j, k + 1, ivar) &
                  - 30._dp*self%u(i, j, k, ivar) + 16._dp*self%u(i, j, k - 1, ivar) &
                  - self%u(i, j, k - 2, ivar)) * idz2 / 12._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_d2dz2

!----------------------------------------------------------------
!+
!  Mixed second partial d^2 f / dx dy on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dxdy(self, ivar, d2fdxdy, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdxdy(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dx, dy, oodxdy

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdxdy)) deallocate(d2fdxdy)
 allocate(d2fdxdy(imin:imax, jmin:jmax, kmin:kmax))
 d2fdxdy = 0._dp

 nord = fd_active_order(order)
 dx = self%dx
 dy = self%dy
 oodxdy = 1._dp / (dx * dy)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdxdy(i, j, k) = (self%u(i + 1, j + 1, k, ivar) - self%u(i + 1, j - 1, k, ivar) &
                  - self%u(i - 1, j + 1, k, ivar) + self%u(i - 1, j - 1, k, ivar)) &
                  * 0.25_dp * oodxdy
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdxdy(i, j, k) = ( &
                  64._dp*(self%u(i + 1, j + 1, k, ivar) - self%u(i + 1, j - 1, k, ivar) &
                  - self%u(i - 1, j + 1, k, ivar) + self%u(i - 1, j - 1, k, ivar)) &
                  - 8._dp*(self%u(i + 2, j + 1, k, ivar) - self%u(i + 2, j - 1, k, ivar) &
                  - self%u(i - 2, j + 1, k, ivar) + self%u(i - 2, j - 1, k, ivar) &
                  + self%u(i + 1, j + 2, k, ivar) - self%u(i + 1, j - 2, k, ivar) &
                  - self%u(i - 1, j + 2, k, ivar) + self%u(i - 1, j - 2, k, ivar)) &
                  + self%u(i + 2, j + 2, k, ivar) - self%u(i + 2, j - 2, k, ivar) &
                  - self%u(i - 2, j + 2, k, ivar) + self%u(i - 2, j - 2, k, ivar)) &
                  * oodxdy / 144._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_d2dxdy

!----------------------------------------------------------------
!+
!  Mixed second partial d^2 f / dx dz on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dxdz(self, ivar, d2fdxdz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdxdz(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dx, dz, oodxdz

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdxdz)) deallocate(d2fdxdz)
 allocate(d2fdxdz(imin:imax, jmin:jmax, kmin:kmax))
 d2fdxdz = 0._dp

 nord = fd_active_order(order)
 dx = self%dx
 dz = self%dz
 oodxdz = 1._dp / (dx * dz)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdxdz(i, j, k) = (self%u(i + 1, j, k + 1, ivar) - self%u(i + 1, j, k - 1, ivar) &
                  - self%u(i - 1, j, k + 1, ivar) + self%u(i - 1, j, k - 1, ivar)) &
                  * 0.25_dp * oodxdz
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdxdz(i, j, k) = ( &
                  64._dp*(self%u(i + 1, j, k + 1, ivar) - self%u(i + 1, j, k - 1, ivar) &
                  - self%u(i - 1, j, k + 1, ivar) + self%u(i - 1, j, k - 1, ivar)) &
                  - 8._dp*(self%u(i + 2, j, k + 1, ivar) - self%u(i + 2, j, k - 1, ivar) &
                  - self%u(i - 2, j, k + 1, ivar) + self%u(i - 2, j, k - 1, ivar) &
                  + self%u(i + 1, j, k + 2, ivar) - self%u(i + 1, j, k - 2, ivar) &
                  - self%u(i - 1, j, k + 2, ivar) + self%u(i - 1, j, k - 2, ivar)) &
                  + self%u(i + 2, j, k + 2, ivar) - self%u(i + 2, j, k - 2, ivar) &
                  - self%u(i - 2, j, k + 2, ivar) + self%u(i - 2, j, k - 2, ivar)) &
                  * oodxdz / 144._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine fd_d2dxdz

!----------------------------------------------------------------
!+
!  Mixed second partial d^2 f / dy dz on interior cells
!+
!----------------------------------------------------------------
subroutine fd_d2dydz(self, ivar, d2fdydz, order)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: ivar
 real(dp), allocatable, intent(out) :: d2fdydz(:,:,:)
 integer, intent(in), optional :: order
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, nord
 real(dp) :: dy, dz, oodydz

 call fd_require_ghost_width(self, order)
 call mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 if (allocated(d2fdydz)) deallocate(d2fdydz)
 allocate(d2fdydz(imin:imax, jmin:jmax, kmin:kmax))
 d2fdydz = 0._dp

 nord = fd_active_order(order)
 dy = self%dy
 dz = self%dz
 oodydz = 1._dp / (dy * dz)

 if (nord == 2) then
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdydz(i, j, k) = (self%u(i, j + 1, k + 1, ivar) - self%u(i, j + 1, k - 1, ivar) &
                  - self%u(i, j - 1, k + 1, ivar) + self%u(i, j - 1, k - 1, ivar)) &
                  * 0.25_dp * oodydz
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    !$omp parallel do default(shared) private(i, j, k)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             d2fdydz(i, j, k) = ( &
                  64._dp*(self%u(i, j + 1, k + 1, ivar) - self%u(i, j + 1, k - 1, ivar) &
                  - self%u(i, j - 1, k + 1, ivar) + self%u(i, j - 1, k - 1, ivar)) &
                  - 8._dp*(self%u(i, j + 2, k + 1, ivar) - self%u(i, j + 2, k - 1, ivar) &
                  - self%u(i, j - 2, k + 1, ivar) + self%u(i, j - 2, k - 1, ivar) &
                  + self%u(i, j + 1, k + 2, ivar) - self%u(i, j + 1, k - 2, ivar) &
                  - self%u(i, j - 1, k + 2, ivar) + self%u(i, j - 1, k - 2, ivar)) &
                  + self%u(i, j + 2, k + 2, ivar) - self%u(i, j + 2, k - 2, ivar) &
                  - self%u(i, j - 2, k + 2, ivar) + self%u(i, j - 2, k - 2, ivar)) &
                  * oodydz / 144._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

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

 call fd_d2dx2(self, ivar, dvar)
 d2f(:, :, :, 1, 1) = dvar
 call fd_d2dy2(self, ivar, dvar)
 d2f(:, :, :, 2, 2) = dvar
 call fd_d2dz2(self, ivar, dvar)
 d2f(:, :, :, 3, 3) = dvar
 call fd_d2dxdy(self, ivar, dvar)
 d2f(:, :, :, 1, 2) = dvar
 d2f(:, :, :, 2, 1) = dvar
 call fd_d2dxdz(self, ivar, dvar)
 d2f(:, :, :, 1, 3) = dvar
 d2f(:, :, :, 3, 1) = dvar
 call fd_d2dydz(self, ivar, dvar)
 d2f(:, :, :, 2, 3) = dvar
 d2f(:, :, :, 3, 2) = dvar

end subroutine fd_hessian

end module fd_operators
