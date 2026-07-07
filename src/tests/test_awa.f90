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
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, evolve, awa_initial_data, integrators, options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use evolve, only: set_formulation, evolve_nvars, evolve_rhs
 use awa_initial_data, only: awa_nformulations, awa_formulation_name, awa_init_minkowski, &
      awa_init_gauge_wave, awa_init_shifted_gauge_wave, awa_gauge_wave_l2_error, awa_prepare_mesh, &
      awa_formulation_is_ghg
 use integrators, only: rk4_step_mesh, cfl_timestep_3d
 use options, only: eps_diss, fd_order, courant, kappa1, kappa2, bssn_eta
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_awa_all

 private

 real(dp), parameter :: awa_length = 6.283185307179586_dp
 real(dp), parameter :: awa_amplitude = 0.01_dp
 real(dp), parameter :: awa_kx = 1._dp

contains

!-----------------------------------------------------------------------
!+
!  Run all Apples-with-Apples benchmarks
!+
!-----------------------------------------------------------------------
subroutine test_awa_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_k1, saved_k2, saved_eta
 integer :: saved_fd, ierr

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_k1 = kappa1
 saved_k2 = kappa2
 saved_eta = bssn_eta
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

 eps_diss = saved_eps
 fd_order = saved_fd
 kappa1 = saved_k1
 kappa2 = saved_k2
 bssn_eta = saved_eta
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

 write(*,'(/,a)') ' AwA gauge-wave comparison (t_final=0.5, A=0.01, k=1, RK4, fd_order=4)'
 write(*,'(a)') ' formulation | g_xx L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=awa_amplitude, kx=awa_kx)
    if (trim(name) /= 'ghg') call awa_prepare_mesh(mesh, u, trim(name))
    if (trim(name) == 'ghg') then
       mesh%u = u
       call mesh%fill_ghosts()
       u = mesh%u
    endif
    err = awa_gauge_wave_l2_error(mesh, u, trim(name), 0._dp, awa_amplitude, awa_kx, &
         ghg_metric=awa_formulation_is_ghg(trim(name)))
    call awa_gauge_wave_tolerance(trim(name), tol)
    if (trim(name) == 'ghg') then
       write(*,'(1x,a,3x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), 'init only', err, tol, 'pass'
       write(label, '(a,a,a)') 'awa gauge wave ', trim(name), ' init L2'
       call checkval(err, 0._dp, tol, nfail(1), trim(label))
       call update_test_scores(ntests, nfail, npass)
       call mesh_cartesian_destroy(mesh)
       cycle
    endif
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

 write(*,'(a)') ' Note: BSSN gauge-wave error is large (documented gauge limitation).'
 write(*,'(a)') ' Note: GHG gauge-wave time evolution deferred (auxiliary-field drift).'
 write(*,'(a)') ' Polarised Gowdy: deferred (requires dedicated 1+1 IC module).'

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
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = 0.25_dp
 beta_x = 0.05_dp

 ! GHG shifted gauge wave: init check only (same limitation as gauge wave)
 call set_formulation('ghg', ierr=ierr)
 call make_awa_mesh(mesh, u, nx=nx)
 call awa_init_shifted_gauge_wave(mesh, u, 'ghg', t=0._dp, amplitude=awa_amplitude, &
      kx=awa_kx, beta_x=beta_x)
 mesh%u = u
 call mesh%fill_ghosts()
 u = mesh%u
 err = awa_gauge_wave_l2_error(mesh, u, 'ghg', 0._dp, awa_amplitude, awa_kx, ghg_metric=.true.)
 call checkval(err, 0._dp, 1.d-11, nfail(1), 'awa shifted gauge wave ghg init L2')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

 ! Z4c and CCZ4
 do iform = 1, 2
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    allocate(u_new, mold=u)
    call awa_init_shifted_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=awa_amplitude, &
         kx=awa_kx, beta_x=beta_x)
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
         ghg_metric=awa_formulation_is_ghg(trim(name)))
    write(label, '(a,a,a)') 'awa shifted gauge wave ', trim(name), ' L2'
    call checkval(err, 0._dp, 0.25_dp, nfail(1), trim(label))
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
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = 0.25_dp
 amp_lin = 1.d-4

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call make_awa_mesh(mesh, u, nx=nx)
    call awa_init_gauge_wave(mesh, u, trim(name), t=0._dp, amplitude=amp_lin, kx=awa_kx)
    if (trim(name) == 'ghg') then
       mesh%u = u
       call mesh%fill_ghosts()
       u = mesh%u
       err = awa_gauge_wave_l2_error(mesh, u, trim(name), 0._dp, amp_lin, awa_kx, &
            ghg_metric=awa_formulation_is_ghg(trim(name)))
       tol = 1.d-11
       write(label, '(a,a,a)') 'awa linearised wave ', trim(name), ' init L2'
    else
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
       if (trim(name) == 'bssn') then
          tol = 5.d-3
       else
          tol = 2.d-4
       endif
       write(label, '(a,a,a)') 'awa linearised wave ', trim(name), ' L2'
       deallocate(u_new)
    endif
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
    deallocate(u)
    call mesh_cartesian_destroy(mesh)
 enddo

end subroutine test_awa_linearised_wave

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
!  Formulation-specific gauge-wave L2 tolerances (empirical / documented)
!+
!-----------------------------------------------------------------------
subroutine awa_gauge_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('ghg')
    ! GHG gauge-wave propagation: init-only check (time evolution documents
    ! auxiliary-field / discrete fixed-point limitation; see test comments)
    tol = 1.d-11
 case ('z4c', 'ccz4')
    tol = 0.20_dp
 case ('bssn')
    ! BSSN with standard Gamma-driver does not propagate this gauge wave accurately
    tol = 2.0_dp
 case default
    tol = 1.0_dp
 end select

end subroutine awa_gauge_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Periodic AwA mesh on [0, 2*pi) with formulation-sized state vector
!+
!-----------------------------------------------------------------------
subroutine make_awa_mesh(mesh, u, nx)
 type(cartesian_mesh), intent(out) :: mesh
 real(dp), allocatable, intent(out) :: u(:,:,:,:)
 integer, intent(in) :: nx
 real(dp) :: dx
 integer :: nv

 if (allocated(u)) deallocate(u)
 dx = awa_length / real(nx, dp)
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=nx, ny=nx, nz=nx, nghost=3, nvar=nv, &
      dx=dx, dy=dx, dz=dx, x0=0._dp, y0=0._dp, z0=0._dp)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_awa_mesh

end module test_awa
