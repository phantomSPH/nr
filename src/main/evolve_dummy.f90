!--------------------------------------------------------------------------!
! NR code — dummy evolution backend (stationary Minkowski stub)
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module evolve_dummy
!
! Placeholder evolution scheme for exercising the evolve dispatcher and
! spacetime-grid export before real BSSN/Z4c/CCZ4/GHG backends exist.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, metric_analytic, geom_c, spacetime_grid
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use metric_analytic, only: metric_minkowski
 use geom_c, only: geom_inverse_metric
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_allocate, &
      spacetime_grid_sqrt_det
 implicit none

 integer, parameter, public :: evolve_dummy_nvar = 1
 integer, parameter, public :: ivar_dummy = 1

 public :: evolve_dummy_nvars
 public :: evolve_dummy_rhs
 public :: evolve_dummy_constraints
 public :: evolve_dummy_to_adm
 public :: evolve_dummy_from_adm
 public :: evolve_dummy_export_spacetime_grid

contains

!----------------------------------------------------------------
!+
!  Number of evolved variables for the dummy scheme
!+
!----------------------------------------------------------------
integer function evolve_dummy_nvars()
 evolve_dummy_nvars = evolve_dummy_nvar
end function evolve_dummy_nvars

!----------------------------------------------------------------
!+
!  RHS for the dummy scheme (stationary: all time derivatives zero)
!+
!----------------------------------------------------------------
subroutine evolve_dummy_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 dudt = 0._dp

end subroutine evolve_dummy_rhs

!----------------------------------------------------------------
!+
!  Constraint norm for the dummy scheme (always zero)
!+
!----------------------------------------------------------------
subroutine evolve_dummy_constraints(mesh, t, u, cnorm, hnorm)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(out), optional :: hnorm

 cnorm = 0._dp
 if (present(hnorm)) hnorm = 0._dp

end subroutine evolve_dummy_constraints

!----------------------------------------------------------------
!+
!  Extract ADM variables from dummy state (flat Minkowski slice)
!+
!----------------------------------------------------------------
subroutine evolve_dummy_to_adm(mesh, t, u, alpha, beta, g3)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: alpha(:,:,:)
 real(dp), intent(out) :: beta(:,:,:,:)
 real(dp), intent(out) :: g3(:,:,:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 alpha = 1._dp
 beta = 0._dp
 g3 = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          g3(1, 1, i, j, k) = 1._dp
          g3(2, 2, i, j, k) = 1._dp
          g3(3, 3, i, j, k) = 1._dp
       enddo
    enddo
 enddo

end subroutine evolve_dummy_to_adm

!----------------------------------------------------------------
!+
!  Populate dummy state from ADM variables (no-op for this stub)
!+
!----------------------------------------------------------------
subroutine evolve_dummy_from_adm(mesh, t, alpha, beta, g3, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: alpha(:,:,:)
 real(dp), intent(in) :: beta(:,:,:,:)
 real(dp), intent(in) :: g3(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 u(:,:, :, ivar_dummy) = 0._dp

end subroutine evolve_dummy_from_adm

!----------------------------------------------------------------
!+
!  Export a Minkowski spacetime grid for Phantom / GRSPH coupling
!+
!----------------------------------------------------------------
subroutine evolve_dummy_export_spacetime_grid(mesh, t, u, grid)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 type(spacetime_grid_type), intent(inout) :: grid
 real(dp) :: gcov(0:3, 0:3), gcon(0:3, 0:3), dg(0:3, 0:3, 0:3), d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: sqrtg_pt
 integer :: i, j, k, mu, nu, d

 call metric_minkowski(gcov, dg, d2g)
 call geom_inverse_metric(gcov, gcon)
 sqrtg_pt = spacetime_grid_sqrt_det(gcov)

 call spacetime_grid_allocate(grid, mesh%nx, mesh%ny, mesh%nz, &
      mesh%dx, mesh%dy, mesh%dz, mesh%x0, mesh%y0, mesh%z0)

 do k = 1, mesh%nz
    do j = 1, mesh%ny
       do i = 1, mesh%nx
          do nu = 0, 3
             do mu = 0, 3
                grid%gcov(mu, nu, i, j, k) = gcov(mu, nu)
                grid%gcon(mu, nu, i, j, k) = gcon(mu, nu)
             enddo
          enddo
          grid%sqrtg(i, j, k) = sqrtg_pt
          do d = 1, 3
             do nu = 0, 3
                do mu = 0, 3
                   grid%metricderivs(mu, nu, d, i, j, k) = 0._dp
                enddo
             enddo
          enddo
       enddo
    enddo
 enddo

end subroutine evolve_dummy_export_spacetime_grid

end module evolve_dummy
