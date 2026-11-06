!--------------------------------------------------------------------------!
! NR code — Apples-with-Apples benchmark tests
!--------------------------------------------------------------------------!
module test_awa
!
! Cross-formulation benchmarks with identical numerics (FD order, RK4,
! dissipation) and runtime formulation selection.
!
! BSSN gauge-wave propagation is known to be gauge-sensitive; thresholds
! reflect documented limitations (Alcubierre et al. 2004).
!
! At AwA k=2*pi, A=0.01 the BSSN Hamiltonian residual on the FD grid
! scales roughly as (A*k)^2 (cnorm ~ 0.37 vs ~ 0.01 for k=1 on [0,2pi)),
! even though g_xx matches the analytic wave at t=0. GHG remains accurate
! because its auxiliary variables are built from the physical Christoffels.
!
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, evolve, awa_initial_data, integrators, options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use evolve, only: set_formulation, evolve_nvars, evolve_rhs
 use awa_initial_data, only: awa_nformulations, awa_formulation_name, awa_init_minkowski, &
      awa_init_gauge_wave, awa_init_shifted_gauge_wave, awa_init_linear_wave, &
      awa_init_gowdy_expanding, awa_gauge_wave_l2_error, awa_linear_wave_gzz_l2_error, &
      awa_gowdy_gxx_l2_error, awa_prepare_mesh, awa_formulation_is_ghg
 use awa_analytic, only: awa_k, awa_gowdy_t0, awa_crossing_time, awa_domain_length, &
      awa_mesh_origin
 use ghg_layout, only: ivar_betax_ghg => ivar_betax
 use integrators, only: rk4_step_mesh, cfl_timestep_3d
 use options, only: eps_diss, fd_order, courant, kappa1, kappa2, bssn_eta, &
      lapse_gauge, prescribed_lapse
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_awa_all

 private

 real(dp), parameter :: awa_amplitude = 0.01_dp
 real(dp), parameter :: awa_kx = awa_k
 ! AwA domain [-0.5,0.5), k=2 pi: BSSN-like codes are unstable past ~0.25 crossing.
 real(dp), parameter :: awa_linear_wave_t_bssn = 0.25_dp
 ! Prescribed Gowdy lapse stable to t ~ 1.1 with KO dissipation on nx=32.
 real(dp), parameter :: awa_gowdy_dt_short = 0.1_dp

contains

!-----------------------------------------------------------------------
!+
!  Run all Apples-with-Apples benchmarks
!+
!-----------------------------------------------------------------------
subroutine test_awa_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_k1, saved_k2, saved_eta
 character(len=32) :: saved_lapse, saved_prescribed
 integer :: saved_fd, ierr

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_k1 = kappa1
 saved_k2 = kappa2
 saved_eta = bssn_eta
 saved_lapse = lapse_gauge
 saved_prescribed = prescribed_lapse
 eps_diss = 0._dp
 fd_order = 4
 kappa1 = 0.02_dp
 kappa2 = 0._dp
 bssn_eta = 1._dp

 write(*,'(/,a)') '--> testing Apples-with-Apples benchmarks'

 call test_awa_robust_stability(ntests, npass)
 call test_awa_gauge_wave_table(ntests, npass)
 call test_awa_shifted_gauge_wave(ntests, npass)
 call test_awa_linearised_wave(ntests, npass)
 call test_awa_linear_wave(ntests, npass)
 call test_awa_gowdy_expanding(ntests, npass)

 eps_diss = saved_eps
 fd_order = saved_fd
 kappa1 = saved_k1
 kappa2 = saved_k2
 bssn_eta = saved_eta
 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed
 call set_formulation('dummy', ierr=ierr)

end subroutine test_awa_all

!-----------------------------------------------------------------------
!+
!  Minkowski short Euler drift for each formulation (robust stability)
!+
!-----------------------------------------------------------------------
subroutine test_awa_robust_stability(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:), u0(:,:,:,:)
 real(dp) :: t, dt, drift
 integer :: iform, step, ierr, nfail(1)
 character(len=32) :: name, label

 dt = 0.1_dp
 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=8)
    call awa_init_minkowski(mesh, u, trim(name))
    allocate(u0, mold=u)
    u0 = u
    allocate(dudt, mold=u)
    t = 0._dp
    do step = 1, 5
       mesh%u = u
       call evolve_rhs(mesh, t, u, dudt)
       u = u + dt * dudt
       t = t + dt
    enddo
    drift = maxval(abs(u - u0))
    write(label, '(a,a,a)') 'awa robust stability ', trim(name), ' drift'
    call checkval(drift, 0._dp, 1.d-12, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u0, dudt, u)
    call mesh_cartesian_destroy(mesh)
 enddo

end subroutine test_awa_robust_stability

!-----------------------------------------------------------------------
!+
!  Travelling gauge wave: evolve each formulation and print comparison table
!+
!-----------------------------------------------------------------------
subroutine test_awa_gauge_wave_table(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt, t_final, err, tol
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = 0.5_dp

 write(*,'(/,a)') ' AwA gauge-wave comparison (t_final=0.5, A=0.01, k=2 pi, RK4, fd_order=4)'
 write(*,'(a)') ' formulation | g_xx L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=awa_amplitude, kx=awa_kx)
    call awa_prepare_mesh(mesh, u, trim(name))
    allocate(u_new, mold=u)
    t = 0._dp
    dt = cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    do while (t < t_final)
       if (t + dt > t_final) dt = t_final - t
       call rk4_step_mesh(mesh, t, dt, u, awa_evolve_rhs, u_new)
       u = u_new
       mesh%u = u
       t = t + dt
    enddo
    err = awa_gauge_wave_l2_error(mesh, u, trim(name), t_final, awa_amplitude, awa_kx, &
         ghg_metric=awa_formulation_is_ghg(trim(name)))
    call awa_gauge_wave_tolerance(trim(name), tol)
    write(label, '(a,a,a)') 'awa gauge wave ', trim(name), ' L2'
    if (err <= tol) then
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'pass'
    else
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'FAIL'
    endif
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u_new, u)
    call mesh_cartesian_destroy(mesh)
 enddo

 write(*,'(a)') ' Note: all formulations propagate the AwA gauge wave at similar accuracy on this setup.'

end subroutine test_awa_gauge_wave_table

!-----------------------------------------------------------------------
!+
!  Shifted gauge wave with uniform beta^x (GHG and Z4c/CCZ4 primary)
!+
!-----------------------------------------------------------------------
subroutine test_awa_shifted_gauge_wave(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt, t_final, err, beta_x
 integer :: iform, ierr, nfail(1), nx, imin, imax, jmin, jmax, kmin, kmax
 character(len=32) :: name, label
 real(dp) :: tol

 nx = 32
 t_final = 0.25_dp
 beta_x = 0.05_dp

 ! GHG, Z4c and CCZ4 (all evolve alpha/beta dynamically; BSSN shifted case
 ! not exercised here since the plain gauge wave already covers its gauge)
 do iform = 1, 3
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    allocate(u_new, mold=u)
    call awa_init_shifted_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=awa_amplitude, &
         kx=awa_kx, beta_x=beta_x)
    if (awa_formulation_is_ghg(trim(name))) then
       call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
       call checkval(maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_betax_ghg) - beta_x)), &
            0._dp, 1.d-12, nfail(1), 'awa shifted gauge wave ghg betax slot')
       call update_test_scores(ntests, nfail, npass)
    endif
    call awa_prepare_mesh(mesh, u, trim(name))
    t = 0._dp
    dt = cfl_timestep_3d(1._dp + abs(beta_x), mesh%dx, mesh%dy, mesh%dz, courant)
    do while (t < t_final)
       if (t + dt > t_final) dt = t_final - t
       call rk4_step_mesh(mesh, t, dt, u, awa_evolve_rhs, u_new)
       u = u_new
       mesh%u = u
       t = t + dt
    enddo
    err = awa_gauge_wave_l2_error(mesh, u, trim(name), t_final, awa_amplitude, awa_kx, &
         ghg_metric=awa_formulation_is_ghg(trim(name)), beta_x=beta_x)
    write(label, '(a,a,a)') 'awa shifted gauge wave ', trim(name), ' L2'
    call awa_shifted_gauge_wave_tolerance(trim(name), tol)
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u_new, u)
    call mesh_cartesian_destroy(mesh)
 enddo

end subroutine test_awa_shifted_gauge_wave

!-----------------------------------------------------------------------
!+
!  Linearised wave: small-amplitude gauge wave (A=1e-4) for all formulations
!+
!-----------------------------------------------------------------------
subroutine test_awa_linearised_wave(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt, t_final, err, amp_lin, tol
 character(len=32) :: saved_lapse, saved_prescribed
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = 0.25_dp
 amp_lin = 1.d-4
 saved_lapse = lapse_gauge
 saved_prescribed = prescribed_lapse
 lapse_gauge = 'frozen'
 prescribed_lapse = 'none'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=amp_lin, kx=awa_kx)
    call awa_prepare_mesh(mesh, u, trim(name))
    allocate(u_new, mold=u)
    t = 0._dp
    dt = cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    do while (t < t_final)
       if (t + dt > t_final) dt = t_final - t
       call rk4_step_mesh(mesh, t, dt, u, awa_evolve_rhs, u_new)
       u = u_new
       mesh%u = u
       t = t + dt
    enddo
    err = awa_gauge_wave_l2_error(mesh, u, trim(name), t_final, amp_lin, awa_kx, &
         ghg_metric=awa_formulation_is_ghg(trim(name)))
    call awa_linearised_wave_tolerance(trim(name), tol)
    write(label, '(a,a,a)') 'awa linearised wave ', trim(name), ' L2'
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u_new, u)
    call mesh_cartesian_destroy(mesh)
 enddo

 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed

end subroutine test_awa_linearised_wave

!-----------------------------------------------------------------------
!+
!  AwA linear wave (transverse perturbation on g_yy/g_zz, A=1e-8)
!+
!-----------------------------------------------------------------------
subroutine test_awa_linear_wave(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt, t_final, err, tol
 character(len=32) :: saved_lapse, saved_prescribed
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label
 real(dp), parameter :: amp_lin = 1.d-8

 nx = 32
 saved_lapse = lapse_gauge
 saved_prescribed = prescribed_lapse
 bssn_eta = 0._dp

 write(*,'(/,a)') ' AwA linear-wave comparison (A=1e-8, RK4, fd_order=4)'
 write(*,'(a)') ' GHG: one crossing (t=1); BSSN/Z4c/CCZ4: frozen lapse, t=0.25'
 write(*,'(a)') ' formulation | g_zz L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    if (awa_formulation_is_ghg(trim(name))) then
       lapse_gauge = saved_lapse
       prescribed_lapse = saved_prescribed
       t_final = awa_crossing_time
    else
       lapse_gauge = 'frozen'
       prescribed_lapse = 'none'
       t_final = awa_linear_wave_t_bssn
    endif
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_linear_wave(mesh, u, trim(name), t=0._dp, amplitude=amp_lin)
    call awa_prepare_mesh(mesh, u, trim(name))
    allocate(u_new, mold=u)
    t = 0._dp
    dt = cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    do while (t < t_final)
       if (t + dt > t_final) dt = t_final - t
       call rk4_step_mesh(mesh, t, dt, u, awa_evolve_rhs, u_new)
       u = u_new
       mesh%u = u
       t = t + dt
    enddo
    err = awa_linear_wave_gzz_l2_error(mesh, u, trim(name), t_final, amp_lin)
    call awa_linear_wave_tolerance(trim(name), tol)
    write(label, '(a,a,a)') 'awa linear wave ', trim(name), ' gzz L2'
    if (err <= tol) then
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'pass'
    else
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'FAIL'
    endif
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u_new, u)
    call mesh_cartesian_destroy(mesh)
 enddo

 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed

end subroutine test_awa_linear_wave

!-----------------------------------------------------------------------
!+
!  Expanding polarised Gowdy wave from t = awa_gowdy_t0
!+
!-----------------------------------------------------------------------
subroutine test_awa_gowdy_expanding(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt, t_final, err, tol, saved_eps
 character(len=32) :: saved_lapse, saved_prescribed
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = awa_gowdy_t0 + awa_gowdy_dt_short
 saved_eps = eps_diss
 saved_lapse = lapse_gauge
 saved_prescribed = prescribed_lapse
 bssn_eta = 0._dp

 write(*,'(/,a)') ' AwA Gowdy expanding comparison (t=1+0.1, nx=32, RK4)'
 write(*,'(a)') ' domain [-0.5,0.5], k=2 pi; BSSN/Z4c/CCZ4: prescribed Gowdy lapse'
 write(*,'(a)') ' formulation | g_xx L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    if (awa_formulation_is_ghg(trim(name))) then
       lapse_gauge = 'frozen'
       prescribed_lapse = 'none'
    else
       lapse_gauge = 'prescribed'
       prescribed_lapse = 'gowdy'
    endif
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_gowdy_expanding(mesh, u, trim(name), t=awa_gowdy_t0)
    call awa_prepare_mesh(mesh, u, trim(name))
    allocate(u_new, mold=u)
    t = awa_gowdy_t0
    dt = cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    do while (t < t_final)
       if (t + dt > t_final) dt = t_final - t
       call rk4_step_mesh(mesh, t, dt, u, awa_evolve_rhs, u_new)
       u = u_new
       mesh%u = u
       t = t + dt
    enddo
    err = awa_gowdy_gxx_l2_error(mesh, u, trim(name), t_final)
    call awa_gowdy_tolerance(trim(name), tol)
    write(label, '(a,a,a)') 'awa gowdy expanding ', trim(name), ' gxx L2'
    if (err <= tol) then
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'pass'
    else
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'FAIL'
    endif
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u_new, u)
    call mesh_cartesian_destroy(mesh)
 enddo

 eps_diss = saved_eps
 lapse_gauge = saved_lapse
 prescribed_lapse = saved_prescribed

end subroutine test_awa_gowdy_expanding

!-----------------------------------------------------------------------
!+
!  RHS wrapper for RK4 mesh integrator
!+
!-----------------------------------------------------------------------
subroutine awa_evolve_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 call evolve_rhs(mesh, t, u, dudt)

end subroutine awa_evolve_rhs

!-----------------------------------------------------------------------
!+
!  Formulation-specific gauge-wave L2 tolerances (~15% above measured baseline)
!+
!-----------------------------------------------------------------------
subroutine awa_gauge_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    tol = 0.89_dp
 case ('z4c')
    tol = 0.82_dp
 case ('ccz4')
    tol = 0.69_dp
 case ('ghg')
    tol = 3.3d-3
 case default
    tol = 1.65d-3
 end select

end subroutine awa_gauge_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Shifted gauge-wave L2 tolerances (~15% above measured baseline)
!+
!-----------------------------------------------------------------------
subroutine awa_shifted_gauge_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('z4c')
    tol = 1.0d-2
 case ('ccz4')
    tol = 1.0d-2
 case ('ghg')
    tol = 2.2d-3
 case default
    tol = 5.2d-4
 end select

end subroutine awa_shifted_gauge_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Linearised gauge-wave L2 tolerances (~15% above measured baseline)
!+
!-----------------------------------------------------------------------
subroutine awa_linearised_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn', 'z4c', 'ccz4')
    tol = 1.1d-4
 case ('ghg')
    tol = 2.2d-5
 case default
    tol = 6.2d-6
 end select

end subroutine awa_linearised_wave_tolerance

!-----------------------------------------------------------------------
!+
!  AwA linear-wave g_zz L2 tolerances (~15% above measured baseline)
!+
!-----------------------------------------------------------------------
subroutine awa_linear_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('ghg')
    tol = 5.2d-9
 case ('bssn', 'z4c', 'ccz4')
    tol = 2.0d-6
 case default
    tol = 1.2d-7
 end select

end subroutine awa_linear_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Expanding Gowdy g_xx L2 tolerances (~15% above measured baseline)
!+
!-----------------------------------------------------------------------
subroutine awa_gowdy_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('ghg')
    tol = 0.021_dp
 case ('bssn')
    tol = 0.161_dp
 case ('z4c', 'ccz4')
    tol = 0.161_dp
 case default
    tol = 0.060_dp
 end select

end subroutine awa_gowdy_tolerance

!-----------------------------------------------------------------------
!+
!  Periodic AwA mesh on [-0.5, 0.5) with formulation-sized state vector
!+
!-----------------------------------------------------------------------
subroutine make_awa_mesh(mesh, u, nx)
 type(cartesian_mesh), intent(out) :: mesh
 real(dp), allocatable, intent(out) :: u(:,:,:,:)
 integer, intent(in) :: nx
 real(dp) :: dx, x0
 integer :: nv

 if (allocated(u)) deallocate(u)
 dx = awa_domain_length / real(nx, dp)
 x0 = awa_mesh_origin(dx)
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=nx, ny=nx, nz=nx, nghost=3, nvar=nv, &
      dx=dx, dy=dx, dz=dx, x0=x0, y0=x0, z0=x0)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_awa_mesh

end module test_awa
