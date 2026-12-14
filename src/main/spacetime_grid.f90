!--------------------------------------------------------------------------!
! NR code — tabulated spacetime metric for GRSPH / Phantom ET coupling
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module spacetime_grid
!
! Grid-stored metric data matching Phantom metric_et_utils array shapes.
! Interior cells use indices 1..nx, 1..ny, 1..nz (no ghost layers).
! Tensor components use mu,nu = 0..3; spatial metric derivatives use
! deriv = 1..3 for d/dx, d/dy, d/dz.
!
! :References: Phantom metric_et_utils
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: spacetime_ncomp = 4
 integer, parameter, public :: spacetime_nspat = 3

 type, public :: spacetime_grid_type
  integer :: nx = 0
  integer :: ny = 0
  integer :: nz = 0
  real(dp) :: dx(3) = 0._dp
  real(dp) :: origin(3) = 0._dp
  real(dp), allocatable :: gcov(:,:,:,:,:)
  real(dp), allocatable :: gcon(:,:,:,:,:)
  real(dp), allocatable :: sqrtg(:,:,:)
  real(dp), allocatable :: metricderivs(:,:,:,:,:,:)
  logical :: is_allocated = .false.
 end type spacetime_grid_type

 public :: spacetime_grid_allocate
 public :: spacetime_grid_deallocate
 public :: spacetime_grid_sqrt_det
 public :: spacetime_grid_fill_derivs
 public :: fill_metric_derivs

contains

!----------------------------------------------------------------
!+
!  Allocate metric arrays on a uniform Cartesian grid
!+
!----------------------------------------------------------------
subroutine spacetime_grid_allocate(grid, nx, ny, nz, dx, dy, dz, x0, y0, z0)
 type(spacetime_grid_type), intent(inout) :: grid
 integer, intent(in) :: nx, ny, nz
 real(dp), intent(in) :: dx, dy, dz, x0, y0, z0

 call spacetime_grid_deallocate(grid)

 grid%nx = nx
 grid%ny = ny
 grid%nz = nz
 grid%dx = [dx, dy, dz]
 grid%origin = [x0, y0, z0]

 allocate(grid%gcov(0:3, 0:3, nx, ny, nz))
 allocate(grid%gcon(0:3, 0:3, nx, ny, nz))
 allocate(grid%sqrtg(nx, ny, nz))
 allocate(grid%metricderivs(0:3, 0:3, 3, nx, ny, nz))

 grid%gcov = 0._dp
 grid%gcon = 0._dp
 grid%sqrtg = 0._dp
 grid%metricderivs = 0._dp
 grid%is_allocated = .true.

end subroutine spacetime_grid_allocate

!----------------------------------------------------------------
!+
!  Release storage held by a spacetime grid
!+
!----------------------------------------------------------------
subroutine spacetime_grid_deallocate(grid)
 type(spacetime_grid_type), intent(inout) :: grid

 if (allocated(grid%gcov)) deallocate(grid%gcov)
 if (allocated(grid%gcon)) deallocate(grid%gcon)
 if (allocated(grid%sqrtg)) deallocate(grid%sqrtg)
 if (allocated(grid%metricderivs)) deallocate(grid%metricderivs)

 grid%nx = 0
 grid%ny = 0
 grid%nz = 0
 grid%dx = 0._dp
 grid%origin = 0._dp
 grid%is_allocated = .false.

end subroutine spacetime_grid_deallocate

!----------------------------------------------------------------
!+
!  sqrt(-det g) for a 4-metric with signature (-,+,+,+)
!+
!----------------------------------------------------------------
real(dp) function spacetime_grid_sqrt_det(gcov)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(dp) :: detg

 detg = gcov(0, 0)*(gcov(1, 1)*(gcov(2, 2)*gcov(3, 3) - gcov(2, 3)*gcov(3, 2)) &
      - gcov(1, 2)*(gcov(2, 1)*gcov(3, 3) - gcov(2, 3)*gcov(3, 1)) &
      + gcov(1, 3)*(gcov(2, 1)*gcov(3, 2) - gcov(2, 2)*gcov(3, 1))) &
      - gcov(0, 1)*(gcov(1, 0)*(gcov(2, 2)*gcov(3, 3) - gcov(2, 3)*gcov(3, 2)) &
      - gcov(1, 2)*(gcov(2, 0)*gcov(3, 3) - gcov(2, 3)*gcov(3, 0)) &
      + gcov(1, 3)*(gcov(2, 0)*gcov(3, 2) - gcov(2, 2)*gcov(3, 0))) &
      + gcov(0, 2)*(gcov(1, 0)*(gcov(2, 1)*gcov(3, 3) - gcov(2, 3)*gcov(3, 1)) &
      - gcov(1, 1)*(gcov(2, 0)*gcov(3, 3) - gcov(2, 3)*gcov(3, 0)) &
      + gcov(1, 3)*(gcov(2, 0)*gcov(3, 1) - gcov(2, 1)*gcov(3, 0))) &
      - gcov(0, 3)*(gcov(1, 0)*(gcov(2, 1)*gcov(3, 2) - gcov(2, 2)*gcov(3, 1)) &
      - gcov(1, 1)*(gcov(2, 0)*gcov(3, 2) - gcov(2, 2)*gcov(3, 0)) &
      + gcov(1, 2)*(gcov(2, 0)*gcov(3, 1) - gcov(2, 1)*gcov(3, 0)))

 if (detg >= 0._dp) then
    spacetime_grid_sqrt_det = 0._dp
 else
    spacetime_grid_sqrt_det = sqrt(-detg)
 endif

end function spacetime_grid_sqrt_det

!----------------------------------------------------------------
!+
!  Fill metricderivs(mu,nu,i,:,:,:) = d g_munu / dx^i by 4th-order
!  centred finite differences of the exported 4-metric. Periodic
!  directions wrap (node n+1 is node 1); otherwise 4th-order one-sided
!  stencils are used on the two nodes nearest each face
!+
!----------------------------------------------------------------
subroutine spacetime_grid_fill_derivs(grid, periodic)
 type(spacetime_grid_type), intent(inout) :: grid
 logical, intent(in) :: periodic(3)

 call fill_metric_derivs([grid%nx, grid%ny, grid%nz], grid%dx, periodic, grid%gcov, grid%metricderivs)

end subroutine spacetime_grid_fill_derivs

!----------------------------------------------------------------
!+
!  Worker for spacetime_grid_fill_derivs on plain arrays: 4th-order
!  derivatives dgcov(mu,nu,i,:,:,:) of gcov along each grid line, in
!  parallel over lines with thread-private line buffers
!+
!----------------------------------------------------------------
subroutine fill_metric_derivs(n, dx, periodic, gcov, dgcov)
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: dx(3)
 logical, intent(in) :: periodic(3)
 real(dp), intent(in) :: gcov(0:, 0:, :, :, :)
 real(dp), intent(out) :: dgcov(0:, 0:, :, :, :, :)
 integer :: i, j, k, mu, nu
 real(dp), allocatable :: f(:), df(:)

 !$omp parallel default(none) shared(n, dx, periodic, gcov, dgcov) private(i, j, k, mu, nu, f, df)
 allocate(f(maxval(n)), df(maxval(n)))
 do nu = 0, 3
    do mu = 0, nu
       ! d/dx
       !$omp do collapse(2)
       do k = 1, n(3)
          do j = 1, n(2)
             f(1:n(1)) = gcov(mu, nu, :, j, k)
             call fd4_line(f, n(1), dx(1), periodic(1), df)
             dgcov(mu, nu, 1, :, j, k) = df(1:n(1))
          enddo
       enddo
       !$omp end do nowait
       ! d/dy
       !$omp do collapse(2)
       do k = 1, n(3)
          do i = 1, n(1)
             f(1:n(2)) = gcov(mu, nu, i, :, k)
             call fd4_line(f, n(2), dx(2), periodic(2), df)
             dgcov(mu, nu, 2, i, :, k) = df(1:n(2))
          enddo
       enddo
       !$omp end do nowait
       ! d/dz
       !$omp do collapse(2)
       do j = 1, n(2)
          do i = 1, n(1)
             f(1:n(3)) = gcov(mu, nu, i, j, :)
             call fd4_line(f, n(3), dx(3), periodic(3), df)
             dgcov(mu, nu, 3, i, j, :) = df(1:n(3))
          enddo
       enddo
       !$omp end do
    enddo
 enddo
 deallocate(f, df)
 ! the metric is symmetric
 !$omp do collapse(2)
 do nu = 0, 3
    do mu = 0, 3
       if (mu > nu) dgcov(mu, nu, :, :, :, :) = dgcov(nu, mu, :, :, :, :)
    enddo
 enddo
 !$omp end do
 !$omp end parallel

end subroutine fill_metric_derivs

!----------------------------------------------------------------
!+
!  4th-order first derivative of f(1:n) with spacing h along a line.
!  Non-periodic lines shorter than 5 nodes fall back to 2nd order
!+
!----------------------------------------------------------------
subroutine fd4_line(f, n, h, periodic, df)
 real(dp), intent(in) :: f(:)
 integer, intent(in) :: n
 real(dp), intent(in) :: h
 logical, intent(in) :: periodic
 real(dp), intent(out) :: df(:)
 integer :: i, im1, im2, ip1, ip2

 df(1:n) = 0._dp
 if (n < 2) return
 if (periodic) then
    do i = 1, n
       im1 = modulo(i - 2, n) + 1
       im2 = modulo(i - 3, n) + 1
       ip1 = modulo(i, n) + 1
       ip2 = modulo(i + 1, n) + 1
       df(i) = (f(im2) - 8._dp*f(im1) + 8._dp*f(ip1) - f(ip2))/(12._dp*h)
    enddo
 elseif (n < 5) then
    df(1) = (f(2) - f(1))/h
    df(n) = (f(n) - f(n-1))/h
    do i = 2, n - 1
       df(i) = (f(i+1) - f(i-1))/(2._dp*h)
    enddo
 else
    df(1) = (-25._dp*f(1) + 48._dp*f(2) - 36._dp*f(3) + 16._dp*f(4) - 3._dp*f(5))/(12._dp*h)
    df(2) = (-3._dp*f(1) - 10._dp*f(2) + 18._dp*f(3) - 6._dp*f(4) + f(5))/(12._dp*h)
    do i = 3, n - 2
       df(i) = (f(i-2) - 8._dp*f(i-1) + 8._dp*f(i+1) - f(i+2))/(12._dp*h)
    enddo
    df(n-1) = (3._dp*f(n) + 10._dp*f(n-1) - 18._dp*f(n-2) + 6._dp*f(n-3) - f(n-4))/(12._dp*h)
    df(n) = (25._dp*f(n) - 48._dp*f(n-1) + 36._dp*f(n-2) - 16._dp*f(n-3) + 3._dp*f(n-4))/(12._dp*h)
 endif

end subroutine fd4_line

end module spacetime_grid
