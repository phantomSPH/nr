!--------------------------------------------------------------------------!
! NR code — scalar wave equation tests and mini-benchmark
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_wave
!
! Unit tests and a resolution study for the scalar wave equation.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, scalar_wave, nr_options, fd_operators,
!                 boundary_conditions, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic, bc_sommerfeld, mesh_interior_limits, mesh_type
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use scalar_wave, only: scalar_wave_nvars, scalar_wave_cfl_dt, scalar_wave_init_mode, &
      scalar_wave_init_gaussian, scalar_wave_analytic, scalar_wave_evolve, scalar_wave_energy, &
      scalar_wave_set_dissipation, scalar_wave_register_travelling_bc, &
      scalar_wave_register_sommerfeld_bc, scalar_wave_clear_bc, ivar_phi, ivar_pi
 use fd_operators, only: fd_d2dx2, fd_d2dy2, fd_d2dz2
 use boundary_conditions, only: bc_set_analytic, bc_clear
 use nr_options, only: wave_speed, rk_order, eps_diss, fd_order, courant
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_wave_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all scalar wave tests
!+
!-----------------------------------------------------------------------
subroutine test_wave_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_courant
 integer :: saved_fd

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_courant = courant
 eps_diss = 0._dp
 fd_order = 2
 courant = 0.5_dp
 call scalar_wave_set_dissipation(.false.)

 call test_wave_traveling_analytic(ntests, npass)
 call test_wave_energy_conservation(ntests, npass)
 call test_wave_resolution_study(ntests, npass)
 call test_wave_outgoing_travelling_analytic(ntests, npass)
 call test_wave_stationary_analytic_convergence(ntests, npass)
 call test_wave_outgoing_pulse(ntests, npass)

 fd_order = saved_fd
 courant = saved_courant
 eps_diss = saved_eps
 call scalar_wave_set_dissipation(.true.)

end subroutine test_wave_all

!-----------------------------------------------------------------------
!+
!  L2 error between numeric phi and analytic travelling-wave solution
!+
!-----------------------------------------------------------------------
function wave_phi_l2_error(m, u, mode_x, mode_y, mode_z, t, c) result(err)
 type(cartesian_mesh), intent(in) :: m
 ! explicit lower bounds are required: a plain assumed-shape u(:,:,:,:) would
 ! silently re-index its lower bound to 1, shifting every access by nghost
 ! cells relative to the mesh's own ghost/interior convention.
 real(dp), intent(in) :: u(1-m%nghost:, 1-m%nghost:, 1-m%nghost:, :)
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(in) :: t, c
 real(dp) :: err
 real(dp), allocatable :: phi_a(:,:,:), pi_a(:,:,:)
 integer :: n

 call scalar_wave_analytic(m, mode_x, mode_y, mode_z, t, phi_a, pi_a, c=c)
 n = m%nx * m%ny * m%nz
 err = sqrt(sum((u(1:m%nx, 1:m%ny, 1:m%nz, ivar_phi) - phi_a)**2) / real(n, dp))

end function wave_phi_l2_error

!-----------------------------------------------------------------------
!+
!  Evolve a travelling wave for a full period without dissipation and
!  check that the discrete energy is conserved to near machine precision
!+
!-----------------------------------------------------------------------
subroutine test_wave_energy_conservation(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: dt, t, e0, e1, drift, t_final
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp), parameter :: c = 1._dp

 write(*,'(/,a)') '--> testing scalar wave energy conservation'

 wave_speed = c
 rk_order = 4
 courant = 0.5_dp
 fd_order = 2

 call mesh_cartesian_init(m, nx=32, ny=32, nz=32, nghost=3, &
      nvar=scalar_wave_nvars(), dx=1._dp/32._dp, dy=1._dp/32._dp, dz=1._dp/32._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 allocate(u_new, mold=m%u)

 call scalar_wave_init_mode(m, u, mode_x=1, mode_y=0, mode_z=0, c=c, t0=0._dp)
 m%u = u
 e0 = scalar_wave_energy(m, u, c=c)

 ! evolve for one full period of the mode (omega = 2*pi*c for mode_x=1 on a unit box)
 t_final = 1._dp
 dt = scalar_wave_cfl_dt(m, c=c)
 t = 0._dp
 do while (t < t_final)
    if (t + dt > t_final) dt = t_final - t
    call scalar_wave_evolve(m, t, dt, u, u_new, c=c)
    u = u_new
    m%u = u
    t = t + dt
 enddo

 e1 = scalar_wave_energy(m, u, c=c)
 if (e0 > 0._dp) then
    drift = abs(e1 - e0) / e0
 else
    drift = 0._dp
 endif
 call checkval(drift, 0._dp, 6.0d-8, nfail(1), 'wave energy drift')
 call update_test_scores(ntests, nfail, npass)

 call mesh_cartesian_destroy(m)

end subroutine test_wave_energy_conservation

!-----------------------------------------------------------------------
!+
!  Travelling-wave solution matches analytic profile after a quarter period
!+
!-----------------------------------------------------------------------
subroutine test_wave_traveling_analytic(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: dt, t, err, t_final
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp), parameter :: c = 1._dp

 write(*,'(/,a)') '--> testing scalar wave vs analytic travelling mode'

 wave_speed = c
 rk_order = 4
 courant = 0.5_dp
 fd_order = 2

 call mesh_cartesian_init(m, nx=32, ny=32, nz=32, nghost=3, &
      nvar=scalar_wave_nvars(), dx=1._dp/32._dp, dy=1._dp/32._dp, dz=1._dp/32._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 allocate(u_new, mold=m%u)

 call scalar_wave_init_mode(m, u, mode_x=1, mode_y=0, mode_z=0, c=c, t0=0._dp)
 m%u = u

 err = wave_phi_l2_error(m, u, 1, 0, 0, 0._dp, c)
 call checkval(err, 0._dp, 1.d-13, nfail(1), 'wave init matches analytic')
 call update_test_scores(ntests, nfail, npass)

 ! evolve for a quarter period (omega = 2*pi*c for mode_x=1 on a unit box)
 t_final = 0.25_dp
 dt = scalar_wave_cfl_dt(m, c=c)
 t = 0._dp
 do while (t < t_final)
    if (t + dt > t_final) dt = t_final - t
    call scalar_wave_evolve(m, t, dt, u, u_new, c=c)
    u = u_new
    m%u = u
    t = t + dt
 enddo

 err = wave_phi_l2_error(m, u, 1, 0, 0, t_final, c)
 ! quarter-period L2 error with 2nd-order FD on 32^3 mesh; observed ~ 2.1e-3
 call checkval(err, 0._dp, 2.45d-3, nfail(1), 'wave phi L2 vs analytic')
 call update_test_scores(ntests, nfail, npass)

 deallocate(u, u_new)
 call mesh_cartesian_destroy(m)

end subroutine test_wave_traveling_analytic

!-----------------------------------------------------------------------
!+
!  Resolution study: error should decrease when the mesh is refined
!+
!-----------------------------------------------------------------------
subroutine wave_error_at_nx(nx, err)
 integer, intent(in) :: nx
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: m
 real(dp) :: dt, t, dx
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp), parameter :: c = 1._dp
 real(dp), parameter :: t_final = 0.05_dp

 fd_order = 2
 courant = 0.5_dp
 dx = 1._dp / real(nx, dp)
 call mesh_cartesian_init(m, nx=nx, ny=nx, nz=nx, nghost=3, nvar=scalar_wave_nvars(), &
      dx=dx, dy=dx, dz=dx, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 allocate(u_new, mold=m%u)

 call scalar_wave_init_mode(m, u, mode_x=1, mode_y=0, mode_z=0, c=c, t0=0._dp)
 m%u = u

 dt = scalar_wave_cfl_dt(m, c=c)
 t = 0._dp
 do while (t < t_final)
    if (t + dt > t_final) dt = t_final - t
    call scalar_wave_evolve(m, t, dt, u, u_new, c=c)
    u = u_new
    m%u = u
    t = t + dt
 enddo

 err = wave_phi_l2_error(m, u, 1, 0, 0, t_final, c)
 call mesh_cartesian_destroy(m)

end subroutine wave_error_at_nx

!-----------------------------------------------------------------------
!+
!  Mini-benchmark: halving dx reduces the L2 error (resolution convergence)
!+
!-----------------------------------------------------------------------
subroutine test_wave_resolution_study(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: err32, err64, ratio

 write(*,'(/,a)') '--> scalar wave resolution study (mini-benchmark)'

 wave_speed = 1._dp
 rk_order = 4
 courant = 0.5_dp
 fd_order = 2

 call wave_error_at_nx(32, err32)
 call wave_error_at_nx(64, err64)

 if (err64 > 0._dp) then
    ratio = err32 / err64
 else
    ratio = 0._dp
 endif
 ! fd_order = 2 in space => halving dx should reduce the L2 error by ~4x
 call checkval(ratio, 4._dp, 1.1d-3, nfail(1), 'wave error decreases on refine (2nd order)')
 call update_test_scores(ntests, nfail, npass)

 call scalar_wave_clear_bc()

end subroutine test_wave_resolution_study

!-----------------------------------------------------------------------
!+
!  Travelling wave on a Sommerfeld mesh with time-dependent analytic outer
!  ghosts (proves non-periodic outer BCs do not corrupt a known solution)
!+
!-----------------------------------------------------------------------
subroutine test_wave_outgoing_travelling_analytic(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: dt, t, t_final, err, c, length
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp), parameter :: t_final_p = 0.25_dp

 write(*,'(/,a)') '--> testing scalar wave travelling mode with analytic outer BC'

 c = 1._dp
 length = 1._dp
 wave_speed = c
 rk_order = 4
 courant = 0.5_dp
 fd_order = 4

 call mesh_cartesian_init(m, nx=32, ny=32, nz=32, nghost=3, nvar=scalar_wave_nvars(), &
      dx=length/32._dp, dy=length/32._dp, dz=length/32._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_sommerfeld, bc_y=bc_sommerfeld, bc_z=bc_sommerfeld)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 allocate(u_new, mold=m%u)

 call scalar_wave_register_travelling_bc(m, mode_x=1, mode_y=0, mode_z=0, c=c)
 call scalar_wave_init_mode(m, u, mode_x=1, mode_y=0, mode_z=0, c=c, t0=0._dp)
 m%u = u

 err = wave_phi_l2_error(m, u, 1, 0, 0, 0._dp, c)
 call checkval(err, 0._dp, 1.d-13, nfail(1), 'wave analytic outer bc init')
 call update_test_scores(ntests, nfail, npass)

 t_final = t_final_p
 dt = scalar_wave_cfl_dt(m, c=c)
 t = 0._dp
 do while (t < t_final)
    if (t + dt > t_final) dt = t_final - t
    call scalar_wave_evolve(m, t, dt, u, u_new, c=c)
    u = u_new
    m%u = u
    t = t + dt
 enddo

 err = wave_phi_l2_error(m, u, 1, 0, 0, t_final, c)
 call checkval(err, 0._dp, 9.7d-6, nfail(1), 'wave analytic outer bc quarter period')
 call update_test_scores(ntests, nfail, npass)

 call scalar_wave_clear_bc()
 deallocate(u, u_new)
 call mesh_cartesian_destroy(m)

end subroutine test_wave_outgoing_travelling_analytic

!-----------------------------------------------------------------------
!+
!  Stationary sin(k x) with analytic outer BC: Laplacian FD error converges
!+
!-----------------------------------------------------------------------
subroutine test_wave_stationary_analytic_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: err16, err32, ratio

 write(*,'(/,a)') '--> testing scalar wave stationary analytic BC convergence'

 fd_order = 4
 call wave_stationary_laplacian_error(16, err16)
 call wave_stationary_laplacian_error(32, err32)
 if (err32 > 0._dp) then
    ratio = err16 / err32
 else
    ratio = 0._dp
 endif
 call checkval(ratio, 16._dp, 0.012_dp, nfail(1), 'wave stationary analytic BC laplacian convergence')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_wave_stationary_analytic_convergence

!-----------------------------------------------------------------------
!+
!  Max |lap(phi) + k^2 phi| for stationary sin with analytic outer ghosts
!+
!-----------------------------------------------------------------------
subroutine wave_stationary_laplacian_error(nx, err)
 integer, intent(in) :: nx
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: m
 real(dp), allocatable :: u(:,:,:,:), d2x(:,:,:), d2y(:,:,:), d2z(:,:,:)
 real(dp) :: length, kx, x, y, z, lap, resid
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 length = 1._dp
 kx = 8._dp * atan(1._dp) / length

 call mesh_cartesian_init(m, nx=nx, ny=nx, nz=nx, nghost=3, nvar=scalar_wave_nvars(), &
      dx=length/real(nx, dp), dy=length/real(nx, dp), dz=length/real(nx, dp), &
      x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_sommerfeld, bc_y=bc_sommerfeld, bc_z=bc_sommerfeld)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 u = 0._dp

 call bc_set_analytic(wave_stationary_sin_profile)
 call mesh_interior_limits(m, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call m%coord(i, j, k, x, y, z)
          u(i, j, k, ivar_phi) = sin(kx * x)
       enddo
    enddo
 enddo
 m%u = u
 call m%fill_ghosts()

 call fd_d2dx2(m, ivar_phi, d2x)
 call fd_d2dy2(m, ivar_phi, d2y)
 call fd_d2dz2(m, ivar_phi, d2z)

 err = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          lap = d2x(i, j, k) + d2y(i, j, k) + d2z(i, j, k)
          resid = abs(lap + kx*kx * u(i, j, k, ivar_phi))
          err = max(err, resid)
       enddo
    enddo
 enddo

 call bc_clear()
 call mesh_cartesian_destroy(m)

end subroutine wave_stationary_laplacian_error

!-----------------------------------------------------------------------
!+
!  Analytic stationary sin(k x) for outer ghost fill (pi = 0)
!+
!-----------------------------------------------------------------------
subroutine wave_stationary_sin_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: length, kx

 length = real(mesh%nx, dp) * mesh%dx
 kx = 8._dp * atan(1._dp) / length

 select case (ivar)
 case (ivar_phi)
    val = sin(kx * x)
 case (ivar_pi)
    val = 0._dp
 case default
    val = 0._dp
 end select

end subroutine wave_stationary_sin_profile

!-----------------------------------------------------------------------
!+
!  Compact Gaussian pulse on a Sommerfeld mesh: after several light-crossing
!  times the interior amplitude falls far below the initial peak (low
!  reflection)
!+
!-----------------------------------------------------------------------
subroutine test_wave_outgoing_pulse(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), imin, imax, jmin, jmax, kmin, kmax
 real(dp) :: dt, t, t_final, c, length, amp0, amp_final, width, xc
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp), parameter :: amp = 1._dp

 write(*,'(/,a)') '--> testing scalar wave outgoing Gaussian pulse (Sommerfeld)'

 c = 1._dp
 length = 1._dp
 width = 0.05_dp
 xc = 0.5_dp * length
 wave_speed = c
 rk_order = 4
 courant = 0.5_dp
 fd_order = 4

 call mesh_cartesian_init(m, nx=48, ny=48, nz=48, nghost=3, nvar=scalar_wave_nvars(), &
      dx=length/48._dp, dy=length/48._dp, dz=length/48._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_sommerfeld, bc_y=bc_sommerfeld, bc_z=bc_sommerfeld)
 call m%allocate_fields()
 allocate(u, mold=m%u)
 allocate(u_new, mold=m%u)

 call scalar_wave_register_sommerfeld_bc(c)
 call scalar_wave_init_gaussian(m, u, xc, xc, xc, width, amp)
 m%u = u
 call mesh_interior_limits(m, imin, imax, jmin, jmax, kmin, kmax)
 amp0 = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_phi)))
 call checkval(amp0, amp, 1.d-3, nfail(1), 'wave outgoing pulse initial amplitude')
 call update_test_scores(ntests, nfail, npass)

 ! light-travel time to the boundary is ~0.5; evolve for three crossing times
 ! so the pulse has left and any reflection would re-enter the interior
 t_final = 1.5_dp
 dt = scalar_wave_cfl_dt(m, c=c)
 t = 0._dp
 do while (t < t_final)
    if (t + dt > t_final) dt = t_final - t
    call scalar_wave_evolve(m, t, dt, u, u_new, c=c)
    u = u_new
    m%u = u
    t = t + dt
 enddo

 amp_final = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_phi)))
 write(*,'(3x,a,es10.3,a,es10.3)') 'pulse max |phi|: initial =', amp0, '  final =', amp_final
 ! reflection coefficient amp_final/amp0 must be small (a few percent)
 call checkval(amp_final / amp0, 0._dp, 5.d-2, nfail(1), 'wave outgoing pulse residual amplitude')
 call update_test_scores(ntests, nfail, npass)

 call scalar_wave_clear_bc()
 deallocate(u, u_new)
 call mesh_cartesian_destroy(m)

end subroutine test_wave_outgoing_pulse

end module test_wave
