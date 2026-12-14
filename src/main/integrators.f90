!--------------------------------------------------------------------------!
! NR code — explicit Runge-Kutta time integrators
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module integrators
!
! Generic RK3 (SSP) and RK4 integrators for ODEs and mesh field systems.
! Includes a CFL timestep estimate for hyperbolic/wave-like problems.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: courant, rk_order (via module nr_options)
!
! :Dependencies: kinds, mesh_base, nr_options
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use nr_options, only: courant
 implicit none

 private

 public :: rk3_ssp_step, rk4_step
 public :: rk3_ssp_step_mesh, rk4_step_mesh
 public :: cfl_timestep_3d, rk_integrator_name

 abstract interface
  subroutine ode_rhs_func(n, t, y, dydt)
   import dp
   integer, intent(in) :: n
   real(dp), intent(in) :: t
   real(dp), intent(in) :: y(n)
   real(dp), intent(out) :: dydt(n)
  end subroutine ode_rhs_func
  subroutine mesh_rhs_func(mesh, t, u, dudt)
   import mesh_type, dp
   class(mesh_type), intent(inout) :: mesh
   real(dp), intent(in) :: t
   real(dp), intent(in) :: u(:,:,:,:)
   real(dp), intent(out) :: dudt(:,:,:,:)
  end subroutine mesh_rhs_func
 end interface

contains

!----------------------------------------------------------------
!+
!  Human-readable integrator label for logging
!+
!----------------------------------------------------------------
character(len=16) function rk_integrator_name(order)
 integer, intent(in) :: order

 select case (order)
 case (3)
    rk_integrator_name = 'RK3-SSP'
 case (4)
    rk_integrator_name = 'RK4'
 case default
    rk_integrator_name = 'RK4'
 end select

end function rk_integrator_name

!----------------------------------------------------------------
!+
!  CFL-limited timestep for a 3D wave with speed c
!+
!----------------------------------------------------------------
pure function cfl_timestep_3d(c, dx, dy, dz, courant_number) result(dt)
 real(dp), intent(in) :: c, dx, dy, dz, courant_number
 real(dp) :: dt
 real(dp) :: hmin

 hmin = min(dx, dy, dz)
 if (c <= 0._dp) then
    dt = 0._dp
 else
    dt = courant_number * hmin / (c * sqrt(3._dp))
 endif

end function cfl_timestep_3d

!----------------------------------------------------------------
!+
!  Classic fourth-order Runge-Kutta step for a generic ODE system
!+
!----------------------------------------------------------------
subroutine rk4_step(n, t, dt, y, rhs, ynew)
 integer, intent(in) :: n
 real(dp), intent(in) :: t, dt
 real(dp), intent(in) :: y(n)
 procedure(ode_rhs_func) :: rhs
 real(dp), intent(out) :: ynew(n)
 real(dp) :: k1(n), k2(n), k3(n), k4(n), yt(n)

 call rhs(n, t, y, k1)
 yt = y + 0.5_dp * dt * k1
 call rhs(n, t + 0.5_dp * dt, yt, k2)
 yt = y + 0.5_dp * dt * k2
 call rhs(n, t + 0.5_dp * dt, yt, k3)
 yt = y + dt * k3
 call rhs(n, t + dt, yt, k4)
 ynew = y + dt / 6._dp * (k1 + 2._dp*k2 + 2._dp*k3 + k4)

end subroutine rk4_step

!----------------------------------------------------------------
!+
!  Third-order strong-stability-preserving Runge-Kutta step (Shu-Osher)
!+
!----------------------------------------------------------------
subroutine rk3_ssp_step(n, t, dt, y, rhs, ynew)
 integer, intent(in) :: n
 real(dp), intent(in) :: t, dt
 real(dp), intent(in) :: y(n)
 procedure(ode_rhs_func) :: rhs
 real(dp), intent(out) :: ynew(n)
 real(dp) :: k1(n), u1(n), k2(n), u2(n), k3(n)

 call rhs(n, t, y, k1)
 u1 = y + dt * k1
 call rhs(n, t + dt, u1, k2)
 u2 = 0.75_dp * y + 0.25_dp * (u1 + dt * k2)
 call rhs(n, t + 0.5_dp * dt, u2, k3)
 ynew = (1._dp / 3._dp) * y + (2._dp / 3._dp) * (u2 + dt * k3)

end subroutine rk3_ssp_step

!----------------------------------------------------------------
!+
!  Add a scaled interior tendency to a mesh field state
!+
!----------------------------------------------------------------
subroutine mesh_axpy_interior(mesh, u, dudt, alpha)
 class(mesh_type), intent(in) :: mesh
 ! explicit lower bounds are required here: a plain assumed-shape u(:,:,:,:)
 ! would silently re-index its lower bound to 1, shifting every access by
 ! nghost cells relative to the mesh's own ghost/interior convention.
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in) :: alpha
 integer :: i, j, k, iv, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 !$omp parallel do default(shared) collapse(2) private(i, j, k, iv)
 do iv = 1, mesh%nvar
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             u(i, j, k, iv) = u(i, j, k, iv) + alpha * dudt(i, j, k, iv)
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine mesh_axpy_interior

!----------------------------------------------------------------
!+
!  Fourth-order Runge-Kutta step on mesh-resident fields
!+
!----------------------------------------------------------------
subroutine rk4_step_mesh(mesh, t, dt, u, rhs, u_new)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t, dt
 ! see note in mesh_axpy_interior on why explicit lower bounds are required
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 procedure(mesh_rhs_func) :: rhs
 real(dp), intent(out) :: u_new(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: k1(:,:,:,:), k2(:,:,:,:), k3(:,:,:,:), k4(:,:,:,:)
 real(dp), allocatable :: utmp(:,:,:,:)

 allocate(k1, mold=u)
 allocate(k2, mold=u)
 allocate(k3, mold=u)
 allocate(k4, mold=u)
 allocate(utmp, mold=u)

 u_new = u
 call rhs(mesh, t, u, k1)
 utmp = u
 call mesh_axpy_interior(mesh, utmp, k1, 0.5_dp * dt)
 mesh%u = utmp
 call mesh%fill_ghosts()
 utmp = mesh%u
 call rhs(mesh, t + 0.5_dp * dt, utmp, k2)

 utmp = u
 call mesh_axpy_interior(mesh, utmp, k2, 0.5_dp * dt)
 mesh%u = utmp
 call mesh%fill_ghosts()
 utmp = mesh%u
 call rhs(mesh, t + 0.5_dp * dt, utmp, k3)

 utmp = u
 call mesh_axpy_interior(mesh, utmp, k3, dt)
 mesh%u = utmp
 call mesh%fill_ghosts()
 utmp = mesh%u
 call rhs(mesh, t + dt, utmp, k4)

 u_new = u
 call mesh_axpy_interior(mesh, u_new, k1, dt / 6._dp)
 call mesh_axpy_interior(mesh, u_new, k2, dt / 3._dp)
 call mesh_axpy_interior(mesh, u_new, k3, dt / 3._dp)
 call mesh_axpy_interior(mesh, u_new, k4, dt / 6._dp)
 mesh%u = u_new
 call mesh%fill_ghosts()
 u_new = mesh%u

end subroutine rk4_step_mesh

!----------------------------------------------------------------
!+
!  Third-order SSP Runge-Kutta step on mesh-resident fields
!+
!----------------------------------------------------------------
subroutine rk3_ssp_step_mesh(mesh, t, dt, u, rhs, u_new)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t, dt
 ! see note in mesh_axpy_interior on why explicit lower bounds are required
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 procedure(mesh_rhs_func) :: rhs
 real(dp), intent(out) :: u_new(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: k1(:,:,:,:), k2(:,:,:,:), k3(:,:,:,:)
 real(dp), allocatable :: u1(:,:,:,:), u2(:,:,:,:)

 allocate(k1, mold=u)
 allocate(k2, mold=u)
 allocate(k3, mold=u)
 allocate(u1, mold=u)
 allocate(u2, mold=u)

 u_new = u
 call rhs(mesh, t, u, k1)
 u1 = u
 call mesh_axpy_interior(mesh, u1, k1, dt)
 mesh%u = u1
 call mesh%fill_ghosts()
 u1 = mesh%u
 call rhs(mesh, t + dt, u1, k2)

 u2 = u
 call mesh_axpy_interior(mesh, u2, k1, 0.25_dp * dt)
 call mesh_axpy_interior(mesh, u2, k2, 0.25_dp * dt)
 mesh%u = u2
 call mesh%fill_ghosts()
 u2 = mesh%u
 call rhs(mesh, t + 0.5_dp * dt, u2, k3)

 u_new = u
 call mesh_axpy_interior(mesh, u_new, k1, dt / 3._dp)
 call mesh_axpy_interior(mesh, u_new, k2, dt / 3._dp)
 call mesh_axpy_interior(mesh, u_new, k3, 2._dp * dt / 3._dp)
 mesh%u = u_new
 call mesh%fill_ghosts()
 u_new = mesh%u

end subroutine rk3_ssp_step_mesh

end module integrators
