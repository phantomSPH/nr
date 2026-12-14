!--------------------------------------------------------------------------!
! NR code — scalar wave equation on the mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module scalar_wave
!
! Evolves the second-order scalar wave equation
!   d^2 phi / dt^2 = c^2 laplacian(phi)
! as a first-order system with conjugate momentum pi = d phi / dt.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: wave_speed, rk_order, courant, fd_order, eps_diss
!
! :Dependencies: kinds, mesh_base, fd_operators, dissipation, integrators, nr_options
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_d2dx2, fd_d2dy2, fd_d2dz2
 use dissipation, only: dissipation_ko_rate
 use integrators, only: rk3_ssp_step_mesh, rk4_step_mesh, cfl_timestep_3d
 use nr_options, only: wave_speed, rk_order, courant, eps_diss
 use boundary_conditions, only: bc_set_analytic, bc_set_sommerfeld_scalar, bc_set_time, bc_clear
 implicit none

 integer, parameter, public :: ivar_phi = 1
 integer, parameter, public :: ivar_pi  = 2

 public :: scalar_wave_nvars
 public :: scalar_wave_cfl_dt
 public :: scalar_wave_rhs
 public :: scalar_wave_energy
 public :: scalar_wave_init_mode
 public :: scalar_wave_init_gaussian
 public :: scalar_wave_analytic
 public :: scalar_wave_register_travelling_bc
 public :: scalar_wave_register_sommerfeld_bc
 public :: scalar_wave_clear_bc
 public :: scalar_wave_evolve
 public :: scalar_wave_set_dissipation

 private

 logical, save :: apply_ko_diss = .true.
 real(dp), save :: rhs_wave_speed = 1._dp
 integer, save :: bc_mode_x = 0
 integer, save :: bc_mode_y = 0
 integer, save :: bc_mode_z = 0
 real(dp), save :: bc_wave_c = 1._dp

 real(dp), parameter :: pi = 4._dp * atan(1._dp)

contains

!----------------------------------------------------------------
!+
!  Number of evolved variables for the scalar wave system
!+
!----------------------------------------------------------------
integer function scalar_wave_nvars()
 scalar_wave_nvars = 2
end function scalar_wave_nvars

!----------------------------------------------------------------
!+
!  CFL timestep for the scalar wave on this mesh
!+
!----------------------------------------------------------------
function scalar_wave_cfl_dt(mesh, c) result(dt)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in), optional :: c
 real(dp) :: dt
 real(dp) :: cc

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif
 dt = cfl_timestep_3d(cc, mesh%dx, mesh%dy, mesh%dz, courant)

end function scalar_wave_cfl_dt

!----------------------------------------------------------------
!+
!  Right-hand side of the first-order scalar wave system
!+
!----------------------------------------------------------------
subroutine scalar_wave_rhs(mesh, t, u, dudt, c, apply_ko)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 ! explicit lower bounds are required here: a plain assumed-shape u(:,:,:,:)
 ! would silently re-index its lower bound to 1, shifting every access by
 ! nghost cells relative to the mesh's own ghost/interior convention.
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: c
 logical, intent(in), optional :: apply_ko
 real(dp) :: cc
 logical :: use_ko
 real(dp), allocatable :: d2x(:,:,:), d2y(:,:,:), d2z(:,:,:)
 real(dp), allocatable :: ko(:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: lap

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif
 use_ko = apply_ko_diss
 if (present(apply_ko)) use_ko = apply_ko

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 dudt = 0._dp

 call fd_d2dx2(mesh, ivar_phi, d2x)
 call fd_d2dy2(mesh, ivar_phi, d2y)
 call fd_d2dz2(mesh, ivar_phi, d2z)

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          lap = d2x(i, j, k) + d2y(i, j, k) + d2z(i, j, k)
          dudt(i, j, k, ivar_phi) = u(i, j, k, ivar_pi)
          dudt(i, j, k, ivar_pi) = cc*cc * lap
       enddo
    enddo
 enddo

 if (use_ko .and. eps_diss > 0._dp) then
    call dissipation_ko_rate(mesh, ivar_phi, ko)
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             dudt(i, j, k, ivar_pi) = dudt(i, j, k, ivar_pi) + ko(i, j, k)
          enddo
       enddo
    enddo
 endif

end subroutine scalar_wave_rhs

!----------------------------------------------------------------
!+
!  Enable or disable Kreiss-Oliger dissipation during evolution
!+
!----------------------------------------------------------------
subroutine scalar_wave_set_dissipation(flag)
 logical, intent(in) :: flag

 apply_ko_diss = flag

end subroutine scalar_wave_set_dissipation

!----------------------------------------------------------------
!+
!  Discrete energy integral (pi^2 + c^2 |grad phi|^2) / 2
!+
!----------------------------------------------------------------
function scalar_wave_energy(mesh, u, c) result(energy)
 class(mesh_type), intent(inout) :: mesh
 ! see note in scalar_wave_rhs on why explicit lower bounds are required
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: c
 real(dp) :: energy
 real(dp) :: cc, vol
 real(dp), allocatable :: ddx(:,:,:), ddy(:,:,:), ddz(:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: grad2, dens

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call fd_ddx(mesh, ivar_phi, ddx)
 call fd_ddy(mesh, ivar_phi, ddy)
 call fd_ddz(mesh, ivar_phi, ddz)

 vol = mesh%dx * mesh%dy * mesh%dz
 energy = 0._dp
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          grad2 = ddx(i, j, k)**2 + ddy(i, j, k)**2 + ddz(i, j, k)**2
          dens = 0.5_dp * (u(i, j, k, ivar_pi)**2 + cc*cc * grad2)
          energy = energy + dens * vol
       enddo
    enddo
 enddo

end function scalar_wave_energy

!----------------------------------------------------------------
!+
!  Wavenumbers for a periodic travelling-wave mode
!+
!----------------------------------------------------------------
subroutine scalar_wave_mode_k(mesh, mode_x, mode_y, mode_z, kx, ky, kz)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(out) :: kx, ky, kz
 real(dp) :: lx, ly, lz

 lx = real(mesh%nx, dp) * mesh%dx
 ly = real(mesh%ny, dp) * mesh%dy
 lz = real(mesh%nz, dp) * mesh%dz
 kx = 2._dp * pi * real(mode_x, dp) / lx
 ky = 2._dp * pi * real(mode_y, dp) / ly
 kz = 2._dp * pi * real(mode_z, dp) / lz

end subroutine scalar_wave_mode_k

!----------------------------------------------------------------
!+
!  Initialise interior fields for a travelling sinusoidal mode
!+
!----------------------------------------------------------------
subroutine scalar_wave_init_mode(mesh, u, mode_x, mode_y, mode_z, c, t0)
 class(mesh_type), intent(inout) :: mesh
 ! see note in scalar_wave_rhs on why explicit lower bounds are required
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(in), optional :: c, t0
 real(dp) :: cc, tt, kx, ky, kz, omega, phase
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: x, y, z

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif
 if (present(t0)) then
    tt = t0
 else
    tt = 0._dp
 endif

 call scalar_wave_mode_k(mesh, mode_x, mode_y, mode_z, kx, ky, kz)
 omega = cc * sqrt(kx*kx + ky*ky + kz*kz)

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          phase = kx*x + ky*y + kz*z - omega*tt
          u(i, j, k, ivar_phi) = sin(phase)
          u(i, j, k, ivar_pi) = -omega * cos(phase)
       enddo
    enddo
 enddo
 call mesh%fill_ghosts()

end subroutine scalar_wave_init_mode

!----------------------------------------------------------------
!+
!  Initialise a compact Gaussian pulse centred at (xc,yc,zc)
!+
!----------------------------------------------------------------
subroutine scalar_wave_init_gaussian(mesh, u, xc, yc, zc, width, amp)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in) :: xc, yc, zc, width, amp
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: x, y, z, r2

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          r2 = (x - xc)**2 + (y - yc)**2 + (z - zc)**2
          u(i, j, k, ivar_phi) = amp * exp(-0.5_dp * r2 / (width*width))
          u(i, j, k, ivar_pi) = 0._dp
       enddo
    enddo
 enddo
 call mesh%fill_ghosts()

end subroutine scalar_wave_init_gaussian

!----------------------------------------------------------------
!+
!  Register travelling-wave analytic values on Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine scalar_wave_register_travelling_bc(mesh, mode_x, mode_y, mode_z, c)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(in), optional :: c

 bc_mode_x = mode_x
 bc_mode_y = mode_y
 bc_mode_z = mode_z
 if (present(c)) then
    bc_wave_c = c
 else
    bc_wave_c = wave_speed
 endif
 call bc_set_analytic(scalar_wave_travelling_profile)

end subroutine scalar_wave_register_travelling_bc

!----------------------------------------------------------------
!+
!  Register dynamical Sommerfeld BC for the scalar wave on outer faces
!+
!----------------------------------------------------------------
subroutine scalar_wave_register_sommerfeld_bc(c)
 real(dp), intent(in), optional :: c
 real(dp) :: cc

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif
 call bc_set_sommerfeld_scalar(cc, ivar_phi=ivar_phi, ivar_pi=ivar_pi)

end subroutine scalar_wave_register_sommerfeld_bc

!----------------------------------------------------------------
!+
!  Clear registered outer boundary profile for the scalar wave
!+
!----------------------------------------------------------------
subroutine scalar_wave_clear_bc()
 call bc_clear()
end subroutine scalar_wave_clear_bc

!----------------------------------------------------------------
!+
!  Analytic boundary profile for a travelling sinusoidal mode
!+
!----------------------------------------------------------------
subroutine scalar_wave_travelling_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: kx, ky, kz, omega, phase

 call scalar_wave_mode_k(mesh, bc_mode_x, bc_mode_y, bc_mode_z, kx, ky, kz)
 omega = bc_wave_c * sqrt(kx*kx + ky*ky + kz*kz)
 phase = kx*x + ky*y + kz*z - omega*t

 select case (ivar)
 case (ivar_phi)
    val = sin(phase)
 case (ivar_pi)
    val = -omega * cos(phase)
 case default
    val = 0._dp
 end select

end subroutine scalar_wave_travelling_profile

!----------------------------------------------------------------
!+
!  Analytic phi and pi at time t for a travelling sinusoidal mode
!+
!----------------------------------------------------------------
subroutine scalar_wave_analytic(mesh, mode_x, mode_y, mode_z, t, phi, pi_field, c)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(in) :: t
 real(dp), allocatable, intent(out) :: phi(:,:,:), pi_field(:,:,:)
 real(dp), intent(in), optional :: c
 real(dp) :: cc, kx, ky, kz, omega, phase
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: x, y, z

 if (present(c)) then
    cc = c
 else
    cc = wave_speed
 endif

 call scalar_wave_mode_k(mesh, mode_x, mode_y, mode_z, kx, ky, kz)
 omega = cc * sqrt(kx*kx + ky*ky + kz*kz)

 allocate(phi(1:mesh%nx, 1:mesh%ny, 1:mesh%nz))
 allocate(pi_field(1:mesh%nx, 1:mesh%ny, 1:mesh%nz))

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          phase = kx*x + ky*y + kz*z - omega*t
          phi(i, j, k) = sin(phase)
          pi_field(i, j, k) = -omega * cos(phase)
       enddo
    enddo
 enddo

end subroutine scalar_wave_analytic

!----------------------------------------------------------------
!+
!  Advance the scalar wave one timestep with the selected RK integrator
!+
!----------------------------------------------------------------
subroutine scalar_wave_evolve(mesh, t, dt, u, u_new, c, apply_ko)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t, dt
 ! see note in scalar_wave_rhs on why explicit lower bounds are required
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: u_new(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: c
 logical, intent(in), optional :: apply_ko

 if (present(c)) then
    rhs_wave_speed = c
 else
    rhs_wave_speed = wave_speed
 endif
 call bc_set_time(t)

 select case (rk_order)
 case (3)
    call rk3_ssp_step_mesh(mesh, t, dt, u, scalar_wave_rhs_wrapper, u_new)
 case default
    call rk4_step_mesh(mesh, t, dt, u, scalar_wave_rhs_wrapper, u_new)
 end select

end subroutine scalar_wave_evolve

!----------------------------------------------------------------
!+
!  Wrapper so mesh RK routines can call scalar_wave_rhs
!+
!----------------------------------------------------------------
subroutine scalar_wave_rhs_wrapper(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 ! see note in scalar_wave_rhs on why explicit lower bounds are required
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 call bc_set_time(t)
 call scalar_wave_rhs(mesh, t, u, dudt, c=rhs_wave_speed)

end subroutine scalar_wave_rhs_wrapper

end module scalar_wave
