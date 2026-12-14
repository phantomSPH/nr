!--------------------------------------------------------------------------!
! NR code — abstract mesh type for field evolution
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module mesh_base
!
! Abstract mesh with ghost cells and multi-component field storage.
! Fields are stored as u(i,j,k,ivar) with i,j,k including ghost layers.
! Interior cells occupy i = 1..nx, j = 1..ny, k = 1..nz.
! Cell-centre coordinates: x = x0 + (i-1)*dx (and similarly for y, z).
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: bc_periodic = 1
 integer, parameter, public :: bc_outgoing = 2
 integer, parameter, public :: bc_sommerfeld = 3
 ! extrapolated ghosts with a Sommerfeld right-hand side (see boundary_radiative)
 integer, parameter, public :: bc_radiative = 4

 public :: mesh_type
 public :: mesh_set_field, mesh_get_field, mesh_interior_limits, mesh_extended_limits
 public :: mesh_periodic_index, mesh_map_to_interior, mesh_is_interior

 type, abstract, public :: mesh_type
  integer :: nx = 0
  integer :: ny = 0
  integer :: nz = 0
  integer :: nghost = 0
  integer :: nvar = 0
  real(dp) :: dx = 0._dp
  real(dp) :: dy = 0._dp
  real(dp) :: dz = 0._dp
  real(dp) :: x0 = 0._dp
  real(dp) :: y0 = 0._dp
  real(dp) :: z0 = 0._dp
  integer :: bc_x = bc_periodic
  integer :: bc_y = bc_periodic
  integer :: bc_z = bc_periodic
  real(dp), allocatable :: u(:,:,:,:)
 contains
  procedure(mesh_coord), deferred :: coord
  procedure(mesh_allocate_fields), deferred :: allocate_fields
  procedure(mesh_deallocate_fields), deferred :: deallocate_fields
  procedure(mesh_fill_ghosts), deferred :: fill_ghosts
  procedure(mesh_copy_fields), deferred :: copy_fields
 end type mesh_type

 interface
  pure subroutine mesh_coord(self, i, j, k, x, y, z)
   import mesh_type, dp
   class(mesh_type), intent(in) :: self
   integer, intent(in) :: i, j, k
   real(dp), intent(out) :: x, y, z
  end subroutine mesh_coord
  subroutine mesh_allocate_fields(self)
   import mesh_type
   class(mesh_type), intent(inout) :: self
  end subroutine mesh_allocate_fields
  subroutine mesh_deallocate_fields(self)
   import mesh_type
   class(mesh_type), intent(inout) :: self
  end subroutine mesh_deallocate_fields
  subroutine mesh_fill_ghosts(self)
   import mesh_type
   class(mesh_type), intent(inout) :: self
  end subroutine mesh_fill_ghosts
  subroutine mesh_copy_fields(self, other)
   import mesh_type
   class(mesh_type), intent(inout) :: self
   class(mesh_type), intent(in) :: other
  end subroutine mesh_copy_fields
 end interface

contains

!----------------------------------------------------------------
!+
!  Periodic wrap of a cell index into 1..n
!+
!----------------------------------------------------------------
pure integer function mesh_periodic_index(i, n)
 integer, intent(in) :: i, n

 mesh_periodic_index = modulo(i - 1, n) + 1

end function mesh_periodic_index

!----------------------------------------------------------------
!+
!  Map indices to the interior range using mesh boundary conditions
!+
!----------------------------------------------------------------
pure subroutine mesh_map_to_interior(self, i, j, k)
 class(mesh_type), intent(in) :: self
 integer, intent(inout) :: i, j, k

 if (self%bc_x == bc_periodic) then
    if (i < 1 .or. i > self%nx) i = mesh_periodic_index(i, self%nx)
 else
    i = max(1, min(self%nx, i))
 endif
 if (self%bc_y == bc_periodic) then
    if (j < 1 .or. j > self%ny) j = mesh_periodic_index(j, self%ny)
 else
    j = max(1, min(self%ny, j))
 endif
 if (self%bc_z == bc_periodic) then
    if (k < 1 .or. k > self%nz) k = mesh_periodic_index(k, self%nz)
 else
    k = max(1, min(self%nz, k))
 endif

end subroutine mesh_map_to_interior

!----------------------------------------------------------------
!+
!  True if (i,j,k) lies in the interior cell range
!+
!----------------------------------------------------------------
pure logical function mesh_is_interior(self, i, j, k)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: i, j, k

 mesh_is_interior = (i >= 1 .and. i <= self%nx .and. &
                     j >= 1 .and. j <= self%ny .and. &
                     k >= 1 .and. k <= self%nz)

end function mesh_is_interior

!----------------------------------------------------------------
!+
!  Interior index limits (including ghost-free domain)
!+
!----------------------------------------------------------------
pure subroutine mesh_interior_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 class(mesh_type), intent(in) :: self
 integer, intent(out) :: imin, imax, jmin, jmax, kmin, kmax

 imin = 1
 imax = self%nx
 jmin = 1
 jmax = self%ny
 kmin = 1
 kmax = self%nz

end subroutine mesh_interior_limits

!----------------------------------------------------------------
!+
!  Extended index limits including ghost cells
!+
!----------------------------------------------------------------
pure subroutine mesh_extended_limits(self, imin, imax, jmin, jmax, kmin, kmax)
 class(mesh_type), intent(in) :: self
 integer, intent(out) :: imin, imax, jmin, jmax, kmin, kmax

 imin = 1 - self%nghost
 imax = self%nx + self%nghost
 jmin = 1 - self%nghost
 jmax = self%ny + self%nghost
 kmin = 1 - self%nghost
 kmax = self%nz + self%nghost

end subroutine mesh_extended_limits

!----------------------------------------------------------------
!+
!  Set a single field component at grid index (i,j,k)
!+
!----------------------------------------------------------------
subroutine mesh_set_field(self, i, j, k, ivar, val)
 class(mesh_type), intent(inout) :: self
 integer, intent(in) :: i, j, k, ivar
 real(dp), intent(in) :: val

 self%u(i, j, k, ivar) = val

end subroutine mesh_set_field

!----------------------------------------------------------------
!+
!  Get a single field component at grid index (i,j,k)
!+
!----------------------------------------------------------------
subroutine mesh_get_field(self, i, j, k, ivar, val)
 class(mesh_type), intent(in) :: self
 integer, intent(in) :: i, j, k, ivar
 real(dp), intent(out) :: val

 val = self%u(i, j, k, ivar)

end subroutine mesh_get_field

end module mesh_base
