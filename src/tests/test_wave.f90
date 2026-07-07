!--------------------------------------------------------------------------!
! NR code — scalar wave equation tests and mini-benchmark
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
! :Dependencies: kinds, mesh_base, mesh_cartesian, scalar_wave, options, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use scalar_wave, only: scalar_wave_nvars, scalar_wave_cfl_dt, scalar_wave_init_mode, &
      scalar_wave_analytic, scalar_wave_evolve, scalar_wave_energy, scalar_wave_set_dissipation, &
      ivar_phi
 use options, only: wave_speed, rk_order, eps_diss, fd_order, courant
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
 call checkval(drift, 0._dp, 8.d-8, nfail(1), 'wave energy drift')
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
 call checkval(err, 0._dp, 2.3d-3, nfail(1), 'wave phi L2 vs analytic')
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
 call checkval(ratio, 4._dp, 2.d-3, nfail(1), 'wave error decreases on refine (2nd order)')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_wave_resolution_study

end module test_wave
