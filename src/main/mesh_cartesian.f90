!--------------------------------------------------------------------------!
! NR code — uniform Cartesian mesh with ghost cells
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module mesh_cartesian
!
! Uniform Cartesian mesh implementation of mesh_type.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, boundary_conditions, boundary_radiative
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_outgoing, bc_sommerfeld, mesh_map_to_interior, mesh_extended_limits
 use boundary_conditions, only: bc_fill_ghosts_cartesian
 use boundary_radiative, only: radiative_fill_ghosts, mesh_is_radiative
 implicit none

 type, public, extends(mesh_type) :: cartesian_mesh
 contains
  procedure :: coord => mesh_cartesian_coord
  procedure :: allocate_fields => mesh_cartesian_allocate_fields
  procedure :: deallocate_fields => mesh_cartesian_deallocate_fields
  procedure :: fill_ghosts => mesh_cartesian_fill_ghosts
  procedure :: copy_fields => mesh_cartesian_copy_fields
 end type cartesian_mesh

 public :: mesh_cartesian_init, mesh_cartesian_destroy

contains

!----------------------------------------------------------------
!+
!  Initialise a uniform Cartesian mesh (does not allocate fields)
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_init(self, nx, ny, nz, nghost, nvar, dx, dy, dz, x0, y0, z0, bc_x, bc_y, bc_z)
 class(cartesian_mesh), intent(inout) :: self
 integer, intent(in) :: nx, ny, nz, nghost, nvar
 real(dp), intent(in) :: dx, dy, dz, x0, y0, z0
 integer, intent(in), optional :: bc_x, bc_y, bc_z

 self%nx = nx
 self%ny = ny
 self%nz = nz
 self%nghost = nghost
 self%nvar = nvar
 self%dx = dx
 self%dy = dy
 self%dz = dz
 self%x0 = x0
 self%y0 = y0
 self%z0 = z0
 self%bc_x = bc_periodic
 self%bc_y = bc_periodic
 self%bc_z = bc_periodic
 if (present(bc_x)) self%bc_x = bc_x
 if (present(bc_y)) self%bc_y = bc_y
 if (present(bc_z)) self%bc_z = bc_z

end subroutine mesh_cartesian_init

!----------------------------------------------------------------
!+
!  Deallocate mesh field storage
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_destroy(self)
 class(cartesian_mesh), intent(inout) :: self

 call self%deallocate_fields()

end subroutine mesh_cartesian_destroy

!----------------------------------------------------------------
!+
!  Cell-centre coordinate at index (i,j,k)
!+
!----------------------------------------------------------------
pure subroutine mesh_cartesian_coord(self, i, j, k, x, y, z)
 class(cartesian_mesh), intent(in) :: self
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: x, y, z

 x = self%x0 + real(i - 1, kind=dp) * self%dx
 y = self%y0 + real(j - 1, kind=dp) * self%dy
 z = self%z0 + real(k - 1, kind=dp) * self%dz

end subroutine mesh_cartesian_coord

!----------------------------------------------------------------
!+
!  Allocate field array u(i,j,k,ivar) with ghost layers
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_allocate_fields(self)
 class(cartesian_mesh), intent(inout) :: self
 integer :: ilo, ihi, jlo, jhi, klo, khi

 if (allocated(self%u)) deallocate(self%u)
 call mesh_extended_limits(self, ilo, ihi, jlo, jhi, klo, khi)
 allocate(self%u(ilo:ihi, jlo:jhi, klo:khi, self%nvar))
 self%u = 0._dp

end subroutine mesh_cartesian_allocate_fields

!----------------------------------------------------------------
!+
!  Deallocate field storage
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_deallocate_fields(self)
 class(cartesian_mesh), intent(inout) :: self

 if (allocated(self%u)) deallocate(self%u)

end subroutine mesh_cartesian_deallocate_fields

!----------------------------------------------------------------
!+
!  Fill ghost cells from interior data using boundary conditions
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_fill_ghosts(self)
 class(cartesian_mesh), intent(inout) :: self
 integer :: i, j, k, iv, ip, jp, kp, istep
 integer :: ilo, ihi, jlo, jhi, klo, khi
 logical :: has_sommerfeld

 if (.not. allocated(self%u)) return

 if (mesh_is_radiative(self)) then
    call radiative_fill_ghosts(self)
    return
 endif

 has_sommerfeld = (self%bc_x == bc_sommerfeld .or. self%bc_y == bc_sommerfeld &
                   .or. self%bc_z == bc_sommerfeld)
 if (has_sommerfeld) then
    call bc_fill_ghosts_cartesian(self)
    return
 endif

 call mesh_extended_limits(self, ilo, ihi, jlo, jhi, klo, khi)

 ! rows (j,k) inside the interior only need their x ghosts; rows with j or
 ! k in a ghost layer are filled along their whole length
 !$omp parallel do default(shared) collapse(2) private(i, j, k, iv, ip, jp, kp, istep)
 do iv = 1, self%nvar
    do k = klo, khi
       do j = jlo, jhi
          istep = 1
          if (j >= 1 .and. j <= self%ny .and. k >= 1 .and. k <= self%nz) istep = self%nx + 1
          i = ilo
          do while (i <= ihi)
             ip = i
             jp = j
             kp = k
             call mesh_map_to_interior(self, ip, jp, kp)
             self%u(i, j, k, iv) = self%u(ip, jp, kp, iv)
             ! skip from the last low ghost (i = 0) past the interior to i = nx + 1
             if (i == 0) then
                i = i + istep
             else
                i = i + 1
             endif
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine mesh_cartesian_fill_ghosts

!----------------------------------------------------------------
!+
!  Copy field values from another mesh of matching shape
!+
!----------------------------------------------------------------
subroutine mesh_cartesian_copy_fields(self, other)
 class(cartesian_mesh), intent(inout) :: self
 class(mesh_type), intent(in) :: other

 if (.not. allocated(other%u)) return
 if (.not. allocated(self%u)) call self%allocate_fields()
 if (size(self%u) /= size(other%u)) return
 self%u = other%u

end subroutine mesh_cartesian_copy_fields

end module mesh_cartesian
