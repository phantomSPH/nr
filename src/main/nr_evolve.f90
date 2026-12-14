!--------------------------------------------------------------------------!
! NR code — runtime evolution formulation dispatcher
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module nr_evolve
!
! Public API for NR evolution.  Callers use only this module; individual
! formulation backends (evolve_dummy, evolve_conformal, evolve_ghg) are selected at runtime.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: evolve_formulation (via options / set_formulation)
!
! :Dependencies: kinds, mesh_base, nr_options, spacetime_grid, evolve_dummy, conformal_layout,
!                evolve_conformal, evolve_ghg
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic
 use nr_options, only: evolve_formulation
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_fill_derivs
 use evolve_dummy, only: evolve_dummy_nvars, evolve_dummy_rhs, evolve_dummy_constraints, &
      evolve_dummy_to_adm, evolve_dummy_from_adm, evolve_dummy_export_spacetime_grid
 use conformal_layout, only: iconf_bssn, iconf_z4c, iconf_ccz4, conformal_nvars, conformal_labels
 use ghg_layout, only: ghg_labels
 use evolve_conformal, only: conformal_rhs, conformal_constraints, conformal_to_adm, &
      conformal_from_adm, conformal_connection, conformal_export_spacetime_grid, conformal_max_expansion
 use evolve_ghg, only: evolve_ghg_nvars, evolve_ghg_rhs, evolve_ghg_constraints, &
      evolve_ghg_to_adm, evolve_ghg_from_adm, evolve_ghg_export_spacetime_grid, evolve_ghg_max_expansion
 implicit none

 integer, parameter, public :: iform_dummy = 0
 integer, parameter, public :: iform_bssn  = iconf_bssn
 integer, parameter, public :: iform_z4c   = iconf_z4c
 integer, parameter, public :: iform_ccz4  = iconf_ccz4
 integer, parameter, public :: iform_ghg   = 4

 integer, public :: iformulation = iform_dummy

 public :: set_formulation
 public :: get_formulation_name
 public :: evolve_nvars
 public :: evolve_var_label
 public :: evolve_rhs
 public :: evolve_constraints
 public :: evolve_to_adm
 public :: evolve_from_adm
 public :: evolve_connection
 public :: evolve_export_spacetime_grid
 public :: evolve_max_expansion
 public :: evolve_apply_options

 private

 character(len=32) :: formulation_names(0:4) = &
      ['dummy                           ', &
       'bssn                            ', &
       'z4c                             ', &
       'ccz4                            ', &
       'ghg                             ']

contains

!----------------------------------------------------------------
!+
!  Select the active evolution formulation by name
!+
!----------------------------------------------------------------
subroutine set_formulation(name, ierr)
 character(len=*), intent(in) :: name
 integer, intent(out), optional :: ierr
 character(len=32) :: key
 integer :: i

 key = adjustl(name)
 do i = lbound(formulation_names, 1), ubound(formulation_names, 1)
    if (trim(adjustl(formulation_names(i))) == trim(key)) then
       iformulation = i
       evolve_formulation = trim(key)
       if (present(ierr)) ierr = 0
       return
    endif
 enddo

 if (present(ierr)) then
    ierr = 1
 else
    write(*,'(a,a,a)') ' ERROR: unknown evolution formulation "', trim(key), '"'
    stop 1
 endif

end subroutine set_formulation

!----------------------------------------------------------------
!+
!  Name of the currently selected formulation
!+
!----------------------------------------------------------------
function get_formulation_name() result(name)
 character(len=32) :: name

 name = trim(adjustl(formulation_names(iformulation)))

end function get_formulation_name

!----------------------------------------------------------------
!+
!  Apply options read from an infile (formulation string + numerics)
!+
!----------------------------------------------------------------
subroutine evolve_apply_options(ierr)
 integer, intent(out), optional :: ierr
 integer :: ier

 ier = 0
 call set_formulation(trim(evolve_formulation), ierr=ier)
 if (present(ierr)) ierr = ier

end subroutine evolve_apply_options

!----------------------------------------------------------------
!+
!  Number of evolved variables for the active formulation
!+
!----------------------------------------------------------------
integer function evolve_nvars()
 select case (iformulation)
 case (iform_dummy)
    evolve_nvars = evolve_dummy_nvars()
 case (iform_bssn, iform_z4c, iform_ccz4)
    evolve_nvars = conformal_nvars(iformulation)
 case (iform_ghg)
    evolve_nvars = evolve_ghg_nvars()
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select
end function evolve_nvars

!----------------------------------------------------------------
!+
!  Name of evolved variable iv of the active formulation
!+
!----------------------------------------------------------------
function evolve_var_label(iv) result(label)
 integer, intent(in) :: iv
 character(len=16) :: label

 select case (iformulation)
 case (iform_bssn, iform_z4c, iform_ccz4)
    label = conformal_labels(iv)
 case (iform_ghg)
    label = ghg_labels(iv)
 case default
    write(label,'(a,i0)') 'u', iv
 end select

end function evolve_var_label

!----------------------------------------------------------------
!+
!  Time derivatives for the active formulation
!+
!----------------------------------------------------------------
subroutine evolve_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_rhs(mesh, t, u, dudt)
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_rhs(iformulation, mesh, t, u, dudt)
 case (iform_ghg)
    call evolve_ghg_rhs(mesh, t, u, dudt)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_rhs

!----------------------------------------------------------------
!+
!  Constraint violation norm for the active formulation (L2 over all
!  constraints), and optionally the L1 norm of the Hamiltonian constraint
!  and the constraints at each point
!+
!----------------------------------------------------------------
subroutine evolve_constraints(mesh, t, u, cnorm, r_excise, r_outer, hnorm, mnorm, fields)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer
 real(dp), intent(out), optional :: hnorm, mnorm
 ! the constraints at each interior point, fields(1:ncon,i,j,k), with H
 ! first and M_i next (conformal formulations only)
 real(dp), intent(out), optional :: fields(:,:,:,:)

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_constraints(mesh, t, u, cnorm, hnorm)
    if (present(mnorm)) mnorm = 0._dp
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_constraints(iformulation, mesh, t, u, cnorm, r_excise, r_outer, hnorm, fields=fields, mnorm=mnorm)
 case (iform_ghg)
    call evolve_ghg_constraints(mesh, t, u, cnorm, r_excise, r_outer, hnorm, mnorm)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_constraints

!----------------------------------------------------------------
!+
!  Extract ADM variables from the active evolution state
!+
!----------------------------------------------------------------
subroutine evolve_to_adm(mesh, t, u, alpha, beta, g3)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: alpha(:,:,:)
 real(dp), intent(out) :: beta(:,:,:,:)
 real(dp), intent(out) :: g3(:,:,:,:,:)

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_to_adm(mesh, t, u, alpha, beta, g3)
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_to_adm(mesh, t, u, alpha, beta, g3)
 case (iform_ghg)
    call evolve_ghg_to_adm(mesh, t, u, alpha, beta, g3)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_to_adm

!----------------------------------------------------------------
!+
!  Initialise evolution state from ADM variables
!+
!----------------------------------------------------------------
subroutine evolve_from_adm(mesh, t, alpha, beta, g3, u, kij)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: alpha(:,:,:)
 real(dp), intent(in) :: beta(:,:,:,:)
 real(dp), intent(in) :: g3(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: kij(:,:,:,:,:)

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_from_adm(mesh, t, alpha, beta, g3, u)
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_from_adm(mesh, t, alpha, beta, g3, u, kij)
    call conformal_connection(mesh, u)
 case (iform_ghg)
    call evolve_ghg_from_adm(mesh, t, alpha, beta, g3, u, kij)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_from_adm

!----------------------------------------------------------------
!+
!  Recompute the derived connection variables (Gammatilde^i of the
!  conformal formulations) of the state by finite differences, once the
!  ghost cells of the mesh hold valid data; evolve_from_adm does this on
!  meshes that fill their own ghost cells, but refined blocks need it again
!  after their ghost cells have been filled by the hierarchy
!+
!----------------------------------------------------------------
subroutine evolve_connection(mesh, u)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 select case (iformulation)
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_connection(mesh, u)
 case default
 end select

end subroutine evolve_connection

!----------------------------------------------------------------
!+
!  Export tabulated metric data for Phantom / GRSPH coupling
!+
!----------------------------------------------------------------
subroutine evolve_export_spacetime_grid(mesh, t, u, grid)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 type(spacetime_grid_type), intent(out) :: grid
 logical :: periodic(3)

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_export_spacetime_grid(mesh, t, u, grid)
 case (iform_bssn, iform_z4c, iform_ccz4)
    call conformal_export_spacetime_grid(mesh, t, u, grid)
 case (iform_ghg)
    call evolve_ghg_export_spacetime_grid(mesh, t, u, grid)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

 ! spatial derivatives of the 4-metric, needed for the GRSPH force
 periodic(1) = (mesh%bc_x == bc_periodic)
 periodic(2) = (mesh%bc_y == bc_periodic)
 periodic(3) = (mesh%bc_z == bc_periodic)
 call spacetime_grid_fill_derivs(grid, periodic)

end subroutine evolve_export_spacetime_grid

!----------------------------------------------------------------
!+
!  Largest volume expansion rate |alpha K| = |d_t ln sqrt(gamma)| (for
!  zero shift) on the mesh, used to limit the timestep
!+
!----------------------------------------------------------------
real(dp) function evolve_max_expansion(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 select case (iformulation)
 case (iform_bssn, iform_z4c, iform_ccz4)
    evolve_max_expansion = conformal_max_expansion(iformulation, mesh, u)
 case (iform_ghg)
    evolve_max_expansion = evolve_ghg_max_expansion(mesh, u)
 case default
    evolve_max_expansion = 0._dp
 end select

end function evolve_max_expansion

end module nr_evolve