!--------------------------------------------------------------------------!
! NR code — runtime evolution formulation dispatcher
!--------------------------------------------------------------------------!
module nr_evolve
!
! Public API for NR evolution.  Callers use only this module; individual
! formulation backends (evolve_dummy, evolve_bssn, …) are selected at runtime.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: evolve_formulation (via options / set_formulation)
!
! :Dependencies: kinds, mesh_base, nr_options, spacetime_grid, evolve_dummy, evolve_bssn, evolve_z4c, evolve_ccz4, evolve_ghg
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic
 use nr_options, only: evolve_formulation
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_fill_derivs
 use evolve_dummy, only: evolve_dummy_nvars, evolve_dummy_rhs, evolve_dummy_constraints, &
      evolve_dummy_to_adm, evolve_dummy_from_adm, evolve_dummy_export_spacetime_grid
 use evolve_bssn, only: evolve_bssn_nvars, evolve_bssn_rhs, evolve_bssn_constraints, &
      evolve_bssn_to_adm, evolve_bssn_from_adm, evolve_bssn_export_spacetime_grid, &
      bssn_conformal_connection
 use evolve_z4c, only: evolve_z4c_nvars, evolve_z4c_rhs, evolve_z4c_constraints, &
      evolve_z4c_to_adm, evolve_z4c_from_adm, evolve_z4c_export_spacetime_grid
 use evolve_ccz4, only: evolve_ccz4_nvars, evolve_ccz4_rhs, evolve_ccz4_constraints, &
      evolve_ccz4_to_adm, evolve_ccz4_from_adm, evolve_ccz4_export_spacetime_grid
 use evolve_ghg, only: evolve_ghg_nvars, evolve_ghg_rhs, evolve_ghg_constraints, &
      evolve_ghg_to_adm, evolve_ghg_from_adm, evolve_ghg_export_spacetime_grid
 implicit none

 integer, parameter, public :: iform_dummy = 0
 integer, parameter, public :: iform_bssn  = 1
 integer, parameter, public :: iform_z4c   = 2
 integer, parameter, public :: iform_ccz4  = 3
 integer, parameter, public :: iform_ghg   = 4

 integer, public :: iformulation = iform_dummy

 public :: set_formulation
 public :: get_formulation_name
 public :: evolve_nvars
 public :: evolve_rhs
 public :: evolve_constraints
 public :: evolve_to_adm
 public :: evolve_from_adm
 public :: evolve_export_spacetime_grid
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
 case (iform_bssn)
    evolve_nvars = evolve_bssn_nvars()
 case (iform_z4c)
    evolve_nvars = evolve_z4c_nvars()
 case (iform_ccz4)
    evolve_nvars = evolve_ccz4_nvars()
 case (iform_ghg)
    evolve_nvars = evolve_ghg_nvars()
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select
end function evolve_nvars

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
 case (iform_bssn)
    call evolve_bssn_rhs(mesh, t, u, dudt)
 case (iform_z4c)
    call evolve_z4c_rhs(mesh, t, u, dudt)
 case (iform_ccz4)
    call evolve_ccz4_rhs(mesh, t, u, dudt)
 case (iform_ghg)
    call evolve_ghg_rhs(mesh, t, u, dudt)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_rhs

!----------------------------------------------------------------
!+
!  Constraint violation norm for the active formulation
!+
!----------------------------------------------------------------
subroutine evolve_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer

 select case (iformulation)
 case (iform_dummy)
    call evolve_dummy_constraints(mesh, t, u, cnorm)
 case (iform_bssn)
    call evolve_bssn_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 case (iform_z4c)
    call evolve_z4c_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 case (iform_ccz4)
    call evolve_ccz4_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 case (iform_ghg)
    call evolve_ghg_constraints(mesh, t, u, cnorm, r_excise, r_outer)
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
 case (iform_bssn)
    call evolve_bssn_to_adm(mesh, t, u, alpha, beta, g3)
 case (iform_z4c)
    call evolve_z4c_to_adm(mesh, t, u, alpha, beta, g3)
 case (iform_ccz4)
    call evolve_ccz4_to_adm(mesh, t, u, alpha, beta, g3)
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
 case (iform_bssn)
    call evolve_bssn_from_adm(mesh, t, alpha, beta, g3, u, kij)
    call bssn_conformal_connection(mesh, u)
 case (iform_z4c)
    call evolve_z4c_from_adm(mesh, t, alpha, beta, g3, u, kij)
    call bssn_conformal_connection(mesh, u)
 case (iform_ccz4)
    call evolve_ccz4_from_adm(mesh, t, alpha, beta, g3, u, kij)
    call bssn_conformal_connection(mesh, u)
 case (iform_ghg)
    call evolve_ghg_from_adm(mesh, t, alpha, beta, g3, u, kij)
 case default
    write(*,'(a,i0,a)') ' ERROR: formulation ', iformulation, ' is not implemented yet'
    stop 1
 end select

end subroutine evolve_from_adm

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
 case (iform_bssn)
    call evolve_bssn_export_spacetime_grid(mesh, t, u, grid)
 case (iform_z4c)
    call evolve_z4c_export_spacetime_grid(mesh, t, u, grid)
 case (iform_ccz4)
    call evolve_ccz4_export_spacetime_grid(mesh, t, u, grid)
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

end module nr_evolve