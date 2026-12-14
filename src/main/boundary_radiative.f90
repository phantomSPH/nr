!--------------------------------------------------------------------------!
! NR code — radiative (Sommerfeld) outer boundary for isolated spacetimes
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module boundary_radiative
!
! Outer boundary condition for asymptotically flat spacetimes on a
! non-periodic Cartesian mesh (faces marked bc_radiative). Every evolved
! field is assumed to behave as an outgoing spherical wave near the
! boundary, u = u_inf + f(t - r/v)/r, so that
!
!   d_t u = -v (x^i/r) d_i u - v (u - u_inf)/r ,
!
! which replaces the right-hand side on the outermost layer of interior
! nodes (one-sided differences across the face). The ghost cells are
! filled by quadratic extrapolation from the interior, so that the centred
! stencils of the nodes next to the boundary remain smooth.
!
! :References: Alcubierre et al. (2000) PRD 62, 044034;
!              Alcubierre (2008), Introduction to 3+1 Numerical Relativity, sec. 5.9
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_radiative, mesh_extended_limits
 implicit none

 public :: radiative_fill_ghosts
 public :: radiative_rhs
 public :: mesh_is_radiative

 private

contains

!----------------------------------------------------------------
!+
!  True if any face of the mesh is radiative
!+
!----------------------------------------------------------------
pure logical function mesh_is_radiative(mesh)
 class(mesh_type), intent(in) :: mesh

 mesh_is_radiative = (mesh%bc_x == bc_radiative .or. mesh%bc_y == bc_radiative &
                      .or. mesh%bc_z == bc_radiative)

end function mesh_is_radiative

!----------------------------------------------------------------
!+
!  Fill the ghost cells of a mesh whose faces are all radiative by
!  quadratic extrapolation, one direction after the other (x, y, z), so
!  that the edges and corners are the tensor product of the 1D
!  extrapolations
!+
!----------------------------------------------------------------
subroutine radiative_fill_ghosts(mesh)
 class(mesh_type), intent(inout) :: mesh
 integer :: ilo, ihi, jlo, jhi, klo, khi, i, j, k, iv, g, ng, nx, ny, nz

 if (.not. allocated(mesh%u)) return
 if (mesh%bc_x /= bc_radiative .or. mesh%bc_y /= bc_radiative .or. mesh%bc_z /= bc_radiative) &
    stop 'radiative_fill_ghosts: all faces must be radiative'
 call mesh_extended_limits(mesh, ilo, ihi, jlo, jhi, klo, khi)
 ng = mesh%nghost
 nx = mesh%nx
 ny = mesh%ny
 nz = mesh%nz

 associate(u => mesh%u)
    !$omp parallel do default(shared) collapse(2) private(i, j, k, g)
    do iv = 1, mesh%nvar
       do k = klo, khi
          do j = jlo, jhi
             do g = 1, ng
                u(1-g, j, k, iv) = extrap(u(2-g, j, k, iv), u(3-g, j, k, iv), u(4-g, j, k, iv))
                u(nx+g, j, k, iv) = extrap(u(nx+g-1, j, k, iv), u(nx+g-2, j, k, iv), u(nx+g-3, j, k, iv))
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
    !$omp parallel do default(shared) collapse(2) private(i, j, k, g)
    do iv = 1, mesh%nvar
       do k = klo, khi
          do i = ilo, ihi
             do g = 1, ng
                u(i, 1-g, k, iv) = extrap(u(i, 2-g, k, iv), u(i, 3-g, k, iv), u(i, 4-g, k, iv))
                u(i, ny+g, k, iv) = extrap(u(i, ny+g-1, k, iv), u(i, ny+g-2, k, iv), u(i, ny+g-3, k, iv))
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
    !$omp parallel do default(shared) collapse(2) private(i, j, k, g)
    do iv = 1, mesh%nvar
       do j = jlo, jhi
          do i = ilo, ihi
             do g = 1, ng
                u(i, j, 1-g, iv) = extrap(u(i, j, 2-g, iv), u(i, j, 3-g, iv), u(i, j, 4-g, iv))
                u(i, j, nz+g, iv) = extrap(u(i, j, nz+g-1, iv), u(i, j, nz+g-2, iv), u(i, j, nz+g-3, iv))
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
 end associate

end subroutine radiative_fill_ghosts

!----------------------------------------------------------------
!+
!  Quadratic extrapolation to the next node from the three nodes
!  f1, f2, f3 at distances 1, 2, 3 inwards
!+
!----------------------------------------------------------------
pure real(dp) function extrap(f1, f2, f3)
 real(dp), intent(in) :: f1, f2, f3

 extrap = 3._dp*f1 - 3._dp*f2 + f3

end function extrap

!----------------------------------------------------------------
!+
!  Replace the right-hand side on the outermost layer of interior nodes
!  of the radiative faces by the Sommerfeld condition, with asymptotic
!  values uinf(ivar) and wave speed v (mesh%u must hold the state with
!  its ghost cells filled)
!+
!----------------------------------------------------------------
subroutine radiative_rhs(mesh, uinf, v, dudt)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: uinf(:), v
 real(dp), intent(inout) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 integer :: i, j, k, iv, nx, ny, nz
 real(dp) :: x, y, z, r, du(3), f(-2:2, 3)

 if (.not. mesh_is_radiative(mesh)) return
 nx = mesh%nx
 ny = mesh%ny
 nz = mesh%nz
 !$omp parallel do default(shared) collapse(2) private(i, j, k, iv, x, y, z, r, du, f)
 do k = 1, nz
    do j = 1, ny
       do i = 1, nx
          if (.not. on_outer_layer(i, j, k, nx, ny, nz)) cycle
          call mesh%coord(i, j, k, x, y, z)
          r = max(sqrt(x*x + y*y + z*z), tiny(r))
          do iv = 1, size(uinf)
             f(:, 1) = mesh%u(i-2:i+2, j, k, iv)
             f(:, 2) = mesh%u(i, j-2:j+2, k, iv)
             f(:, 3) = mesh%u(i, j, k-2:k+2, iv)
             du(1) = d1_onesided(f(:, 1), i, nx, mesh%dx)
             du(2) = d1_onesided(f(:, 2), j, ny, mesh%dy)
             du(3) = d1_onesided(f(:, 3), k, nz, mesh%dz)
             dudt(i, j, k, iv) = -v*(x*du(1) + y*du(2) + z*du(3))/r - v*(mesh%u(i, j, k, iv) - uinf(iv))/r
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine radiative_rhs

!----------------------------------------------------------------
!+
!  True for a node on the outermost layer of the interior
!+
!----------------------------------------------------------------
pure logical function on_outer_layer(i, j, k, nx, ny, nz)
 integer, intent(in) :: i, j, k, nx, ny, nz

 on_outer_layer = (i == 1 .or. i == nx .or. j == 1 .or. j == ny .or. k == 1 .or. k == nz)

end function on_outer_layer

!----------------------------------------------------------------
!+
!  First derivative at node i of 1..n along a line, given the values
!  f(-2:2) at i-2..i+2: second-order one-sided inwards on the first and
!  last node, centred otherwise
!+
!----------------------------------------------------------------
pure real(dp) function d1_onesided(f, i, n, h)
 real(dp), intent(in) :: f(-2:2), h
 integer, intent(in) :: i, n

 if (i == 1) then
    d1_onesided = (-3._dp*f(0) + 4._dp*f(1) - f(2))/(2._dp*h)
 elseif (i == n) then
    d1_onesided = (3._dp*f(0) - 4._dp*f(-1) + f(-2))/(2._dp*h)
 else
    d1_onesided = (f(1) - f(-1))/(2._dp*h)
 endif

end function d1_onesided

end module boundary_radiative
