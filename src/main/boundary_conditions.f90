!--------------------------------------------------------------------------!
! NR code — outer boundary conditions for Cartesian meshes
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module boundary_conditions
!
! Ghost-cell filling for radiative (Sommerfeld) and prescribed analytic outer
! boundaries. Used when mesh%bc_* == bc_sommerfeld on a face; periodic and
! zero-gradient (bc_outgoing) paths remain in mesh_cartesian otherwise.
!
! :References: Alcubierre, Introduction to 3+1 Numerical Relativity
!
! :Owner: NR developers
!
! :Runtime parameters: None (callers register profiles via bc_set_analytic)
!
! :Dependencies: kinds, mesh_base
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_outgoing, bc_sommerfeld, &
                      mesh_is_interior, mesh_periodic_index, mesh_extended_limits
 implicit none

 integer, parameter, public :: bc_fill_none = 0
 integer, parameter, public :: bc_fill_analytic = 1
 integer, parameter, public :: bc_fill_sommerfeld = 2

 public :: bc_clear
 public :: bc_set_time
 public :: bc_set_analytic
 public :: bc_set_sommerfeld_scalar
 public :: bc_fill_ghosts_cartesian
 public :: bc_on_sommerfeld_face

 private

 integer, save :: bc_active_fill = bc_fill_none
 real(dp), save :: bc_fill_t = 0._dp
 real(dp), save :: bc_sommerfeld_c = 1._dp
 integer, save :: bc_sommerfeld_ivar_phi = 1
 integer, save :: bc_sommerfeld_ivar_pi = 2

 abstract interface
  subroutine bc_analytic_profile(mesh, t, x, y, z, ivar, val)
   import mesh_type, dp
   class(mesh_type), intent(in) :: mesh
   real(dp), intent(in) :: t, x, y, z
   integer, intent(in) :: ivar
   real(dp), intent(out) :: val
  end subroutine bc_analytic_profile
 end interface

 procedure(bc_analytic_profile), pointer, save :: bc_analytic_fn => null()

contains

!----------------------------------------------------------------
!+
!  Clear any registered outer-boundary profile (revert to mesh defaults)
!+
!----------------------------------------------------------------
subroutine bc_clear()
 bc_active_fill = bc_fill_none
 bc_fill_t = 0._dp
 bc_analytic_fn => null()
end subroutine bc_clear

!----------------------------------------------------------------
!+
!  Time coordinate passed to analytic boundary profiles
!+
!----------------------------------------------------------------
subroutine bc_set_time(t)
 real(dp), intent(in) :: t

 bc_fill_t = t
end subroutine bc_set_time

!----------------------------------------------------------------
!+
!  Register a prescribed analytic outer profile for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine bc_set_analytic(profile)
 procedure(bc_analytic_profile) :: profile

 bc_active_fill = bc_fill_analytic
 bc_analytic_fn => profile
end subroutine bc_set_analytic

!----------------------------------------------------------------
!+
!  Use first-order Sommerfeld extrapolation for a scalar wave pair
!  (phi, pi) on faces marked bc_sommerfeld
!+
!----------------------------------------------------------------
subroutine bc_set_sommerfeld_scalar(c, ivar_phi, ivar_pi)
 real(dp), intent(in) :: c
 integer, intent(in), optional :: ivar_phi, ivar_pi

 bc_active_fill = bc_fill_sommerfeld
 bc_sommerfeld_c = c
 if (present(ivar_phi)) bc_sommerfeld_ivar_phi = ivar_phi
 if (present(ivar_pi)) bc_sommerfeld_ivar_pi = ivar_pi
 bc_analytic_fn => null()
end subroutine bc_set_sommerfeld_scalar

!----------------------------------------------------------------
!+
!  True if (i,j,k) lies on a ghost layer adjacent to a Sommerfeld face
!+
!----------------------------------------------------------------
pure logical function bc_on_sommerfeld_face(mesh, i, j, k)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: i, j, k
 logical :: on_face

 on_face = .false.
 if (mesh%bc_x == bc_sommerfeld .and. (i < 1 .or. i > mesh%nx)) on_face = .true.
 if (mesh%bc_y == bc_sommerfeld .and. (j < 1 .or. j > mesh%ny)) on_face = .true.
 if (mesh%bc_z == bc_sommerfeld .and. (k < 1 .or. k > mesh%nz)) on_face = .true.
 bc_on_sommerfeld_face = on_face

end function bc_on_sommerfeld_face

!----------------------------------------------------------------
!+
!  Fill ghost cells on a Cartesian mesh (periodic, Neumann, or Sommerfeld)
!+
!----------------------------------------------------------------
subroutine bc_fill_ghosts_cartesian(mesh)
 class(mesh_type), intent(inout) :: mesh
 integer :: ilo, ihi, jlo, jhi, klo, khi

 if (.not. allocated(mesh%u)) return

 call mesh_extended_limits(mesh, ilo, ihi, jlo, jhi, klo, khi)

 select case (bc_active_fill)
 case (bc_fill_analytic)
    call bc_fill_analytic_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 case (bc_fill_sommerfeld)
    call bc_fill_sommerfeld_scalar_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 case default
    call bc_fill_default_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 end select

end subroutine bc_fill_ghosts_cartesian

!----------------------------------------------------------------
!+
!  Periodic wrap and zero-gradient copy for non-Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine bc_fill_default_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 class(mesh_type), intent(inout) :: mesh
 integer, intent(in) :: ilo, ihi, jlo, jhi, klo, khi
 integer :: i, j, k, iv, ip, jp, kp

 do iv = 1, mesh%nvar
    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi
             if (mesh_is_interior(mesh, i, j, k)) cycle
             if (bc_on_sommerfeld_face(mesh, i, j, k)) cycle
             ip = i
             jp = j
             kp = k
             call bc_map_ghost_to_interior(mesh, ip, jp, kp)
             mesh%u(i, j, k, iv) = mesh%u(ip, jp, kp, iv)
          enddo
       enddo
    enddo
 enddo

end subroutine bc_fill_default_ghosts

!----------------------------------------------------------------
!+
!  Prescribed analytic values at ghost centres on Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine bc_fill_analytic_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 class(mesh_type), intent(inout) :: mesh
 integer, intent(in) :: ilo, ihi, jlo, jhi, klo, khi
 integer :: i, j, k, iv
 real(dp) :: x, y, z, val

 if (.not. associated(bc_analytic_fn)) return

 do iv = 1, mesh%nvar
    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi
             if (mesh_is_interior(mesh, i, j, k)) cycle
             if (.not. bc_on_sommerfeld_face(mesh, i, j, k)) then
                call bc_fill_one_default(mesh, i, j, k, iv)
                cycle
             endif
             call mesh%coord(i, j, k, x, y, z)
             call bc_analytic_fn(mesh, bc_fill_t, x, y, z, iv, val)
             mesh%u(i, j, k, iv) = val
          enddo
       enddo
    enddo
 enddo

end subroutine bc_fill_analytic_ghosts

!----------------------------------------------------------------
!+
!  First-order Sommerfeld extrapolation for scalar wave (phi, pi)
!
!  Outgoing characteristics on each face: phi_ghost = phi_in - (dx/c)*pi_in
!  along the outward normal (pi = d phi/dt, c = wave speed); pi is copied
!  from the inward neighbour.
!+
!----------------------------------------------------------------
subroutine bc_fill_sommerfeld_scalar_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)
 class(mesh_type), intent(inout) :: mesh
 integer, intent(in) :: ilo, ihi, jlo, jhi, klo, khi
 integer :: ng, i, j, k, iv, ip, jp, kp
 real(dp) :: dxn, phi_i, pi_i

 if (bc_sommerfeld_c <= 0._dp) return

 ! periodic / Neumann fill everywhere first so corner neighbours are valid
 call bc_fill_default_ghosts(mesh, ilo, ihi, jlo, jhi, klo, khi)

 ! overwrite Sommerfeld faces layer by layer from the interior outward
 do ng = 1, mesh%nghost
    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi
             if (mesh_is_interior(mesh, i, j, k)) cycle
             if (.not. bc_on_sommerfeld_face(mesh, i, j, k)) cycle

             ! x faces
             if (mesh%bc_x == bc_sommerfeld) then
                if (i < 1 .and. 1 - i == ng) then
                   ip = i + 1
                   dxn = mesh%dx
                   phi_i = mesh%u(ip, j, k, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(ip, j, k, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                elseif (i > mesh%nx .and. i - mesh%nx == ng) then
                   ip = i - 1
                   dxn = mesh%dx
                   phi_i = mesh%u(ip, j, k, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(ip, j, k, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                endif
             endif

             ! y faces
             if (mesh%bc_y == bc_sommerfeld) then
                if (j < 1 .and. 1 - j == ng) then
                   jp = j + 1
                   dxn = mesh%dy
                   phi_i = mesh%u(i, jp, k, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(i, jp, k, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                elseif (j > mesh%ny .and. j - mesh%ny == ng) then
                   jp = j - 1
                   dxn = mesh%dy
                   phi_i = mesh%u(i, jp, k, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(i, jp, k, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                endif
             endif

             ! z faces
             if (mesh%bc_z == bc_sommerfeld) then
                if (k < 1 .and. 1 - k == ng) then
                   kp = k + 1
                   dxn = mesh%dz
                   phi_i = mesh%u(i, j, kp, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(i, j, kp, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                elseif (k > mesh%nz .and. k - mesh%nz == ng) then
                   kp = k - 1
                   dxn = mesh%dz
                   phi_i = mesh%u(i, j, kp, bc_sommerfeld_ivar_phi)
                   pi_i = mesh%u(i, j, kp, bc_sommerfeld_ivar_pi)
                   mesh%u(i, j, k, bc_sommerfeld_ivar_phi) = phi_i - dxn/bc_sommerfeld_c * pi_i
                   mesh%u(i, j, k, bc_sommerfeld_ivar_pi) = pi_i
                endif
             endif
          enddo
       enddo
    enddo
 enddo

 ! copy any remaining non-sommerfeld ghost variables by default mapping
 do iv = 1, mesh%nvar
    if (iv == bc_sommerfeld_ivar_phi .or. iv == bc_sommerfeld_ivar_pi) cycle
    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi
             if (mesh_is_interior(mesh, i, j, k)) cycle
             if (bc_on_sommerfeld_face(mesh, i, j, k)) cycle
             call bc_fill_one_default(mesh, i, j, k, iv)
          enddo
       enddo
    enddo
 enddo

end subroutine bc_fill_sommerfeld_scalar_ghosts

!----------------------------------------------------------------
!+
!  Map a ghost index to an interior source cell (periodic or Neumann)
!+
!----------------------------------------------------------------
subroutine bc_map_ghost_to_interior(mesh, i, j, k)
 class(mesh_type), intent(in) :: mesh
 integer, intent(inout) :: i, j, k

 if (mesh%bc_x == bc_periodic) then
    if (i < 1 .or. i > mesh%nx) i = mesh_periodic_index(i, mesh%nx)
 else
    i = max(1, min(mesh%nx, i))
 endif
 if (mesh%bc_y == bc_periodic) then
    if (j < 1 .or. j > mesh%ny) j = mesh_periodic_index(j, mesh%ny)
 else
    j = max(1, min(mesh%ny, j))
 endif
 if (mesh%bc_z == bc_periodic) then
    if (k < 1 .or. k > mesh%nz) k = mesh_periodic_index(k, mesh%nz)
 else
    k = max(1, min(mesh%nz, k))
 endif

end subroutine bc_map_ghost_to_interior

!----------------------------------------------------------------
!+
!  Fill one ghost cell from the interior mapping for a single variable
!+
!----------------------------------------------------------------
subroutine bc_fill_one_default(mesh, i, j, k, iv)
 class(mesh_type), intent(inout) :: mesh
 integer, intent(in) :: i, j, k, iv
 integer :: ip, jp, kp

 ip = i
 jp = j
 kp = k
 call bc_map_ghost_to_interior(mesh, ip, jp, kp)
 mesh%u(i, j, k, iv) = mesh%u(ip, jp, kp, iv)

end subroutine bc_fill_one_default

end module boundary_conditions
