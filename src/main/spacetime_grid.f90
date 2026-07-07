!--------------------------------------------------------------------------!
! NR code — tabulated spacetime metric for GRSPH / Phantom ET coupling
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

end module spacetime_grid
