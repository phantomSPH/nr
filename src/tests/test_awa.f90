!--------------------------------------------------------------------------!
! NR code — Apples-with-Apples benchmark tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_awa
!
! Cross-formulation benchmarks with identical numerics (FD order, RK4,
! dissipation) and runtime formulation selection.
!
! Tolerances are set just above the measured errors on these grids.
!
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, nr_evolve, awa_initial_data, integrators, nr_options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints
 use awa_initial_data, only: awa_nformulations, awa_formulation_name, awa_init_minkowski, &
      awa_init_gauge_wave, awa_init_shifted_gauge_wave, awa_init_linear_wave, &
      awa_init_gowdy_expanding, awa_gauge_wave_l2_error, awa_linear_wave_gzz_l2_error, &
      awa_gowdy_gxx_l2_error, awa_prepare_mesh, awa_formulation_is_ghg
 use awa_analytic, only: awa_k, awa_gowdy_t0, awa_crossing_time, awa_domain_length, &
      awa_mesh_origin
 use ghg_layout, only: ivar_betax_ghg => ivar_betax
 use integrators, only: rk4_step_mesh, cfl_timestep_3d
 use nr_options, only: eps_diss, fd_order, courant, kappa1, kappa2, bssn_eta, &
      lapse_gauge, prescribed_lapse, harmonic_f
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_awa_all

 private

 real(dp), parameter :: awa_amplitude = 0.01_dp
 ! gauge settings saved by set_harmonic_gauge and restored by restore_gauge
 character(len=32) :: saved_gauge_lapse
 real(dp) :: saved_gauge_eta, saved_gauge_f
 real(dp), parameter :: awa_kx = awa_k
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
 call test_awa_initial_constraints(ntests, npass)
 call test_awa_gauge_wave_table(ntests, npass)
 call test_awa_gauge_wave_long(ntests, npass)
 call test_awa_gauge_wave_dissipation(ntests, npass)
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
!  Constraint violation of the analytic initial data converges at the
!  finite-difference order (nx=16 -> 32) for each formulation, so that
!  the residual is truncation error rather than an error in the data
!+
!-----------------------------------------------------------------------
subroutine test_awa_initial_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm(2), ratio, tol
 integer :: iform, iprob, ires, ierr, nfail(1)
 logical :: at_roundoff
 character(len=32) :: name
 character(len=64) :: label
 character(len=12), parameter :: probname(3) = [character(len=12) :: 'gauge wave', 'linear wave', 'gowdy']

 do iprob = 1, 3
    do iform = 0, awa_nformulations - 1
       call awa_formulation_name(iform, name)
       call set_formulation(trim(name), ierr=ierr)
       do ires = 1, 2
          call make_awa_mesh(mesh, u, nx=8*2**ires)
          select case (iprob)
          case (1)
             t = 0._dp
             call awa_init_gauge_wave(mesh, u, trim(name), t=t, amplitude=awa_amplitude, kx=awa_kx)
          case (2)
             t = 0._dp
             call awa_init_linear_wave(mesh, u, trim(name), t=t, amplitude=1.d-8)
          case default
             t = awa_gowdy_t0
             call awa_init_gowdy_expanding(mesh, u, trim(name), t=t)
          end select
          call awa_prepare_mesh(mesh, u, trim(name))
          call evolve_constraints(mesh, t, u, cnorm(ires))
          deallocate(u)
          call mesh_cartesian_destroy(mesh)
       enddo
       ratio = cnorm(1)/max(cnorm(2), tiny(1._dp))
       write(*,'(a,a12,a,a6,a,2es11.3,a,f8.2)') '   ', probname(iprob), ' ', trim(name), &
            ' cnorm(16,32) = ', cnorm, ' ratio = ', ratio
       call initial_constraint_tolerance(iprob, trim(name), at_roundoff, tol)
       if (at_roundoff) then
          write(label, '(a,a,a,a)') 'awa initial constraint roundoff ', trim(probname(iprob)), ' ', trim(name)
          call checkval(cnorm(2), 0._dp, tol, nfail(1), trim(label))
       else
          write(label, '(a,a,a,a)') 'awa initial constraint order ', trim(probname(iprob)), ' ', trim(name)
          call checkval(ratio, 16._dp, tol, nfail(1), trim(label))
       endif
       call update_test_scores(ntests, nfail, npass)
    enddo
 enddo

end subroutine test_awa_initial_constraints

!-----------------------------------------------------------------------
!+
!  Expected behaviour of the initial-data constraint norm: either exact on
!  the grid (round-off; the linear wave for all formulations, and the 1D
!  gauge wave for GHG, whose constraints use only first derivatives) or 4th
!  order convergence from nx=16 to 32 (relative tolerance on the ratio 16)
!+
!-----------------------------------------------------------------------
subroutine initial_constraint_tolerance(iprob, formulation, at_roundoff, tol)
 integer, intent(in) :: iprob
 character(len=*), intent(in) :: formulation
 logical, intent(out) :: at_roundoff
 real(dp), intent(out) :: tol
 logical :: is_ghg, is_bssn

 is_ghg = (formulation == 'ghg')
 is_bssn = (formulation == 'bssn')
 at_roundoff = (iprob == 2 .or. (iprob == 1 .and. is_ghg))
 select case (iprob)
 case (1)
    if (is_ghg) then
       tol = 1.3d-13
    elseif (is_bssn) then
       tol = 2.0d-2
    else
       tol = 2.6d-2
    endif
 case (2)
    if (is_bssn) then
       tol = 1.7d-13
    else
       tol = 2.6d-13
    endif
 case default
    if (is_ghg) then
       tol = 7.9d-2
    elseif (is_bssn) then
       tol = 0.146_dp
    else
       tol = 4.5d-2
    endif
 end select

end subroutine initial_constraint_tolerance

!-----------------------------------------------------------------------
!+
!  Travelling gauge wave: evolve each formulation and print comparison table
!+
!-----------------------------------------------------------------------
subroutine test_awa_gauge_wave_table(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: err, tol
 integer :: iform, ierr, nfail(1)
 character(len=32) :: name, label

 call set_harmonic_gauge()

 write(*,'(/,a)') ' AwA gauge-wave comparison (t_final=0.5, A=0.01, k=2 pi, RK4, fd_order=4)'
 write(*,'(a)') ' formulation | g_xx L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call gauge_wave_error(trim(name), 32, 0.5_dp, err)
    call awa_gauge_wave_tolerance(trim(name), tol)
    write(label, '(a,a,a)') 'awa gauge wave ', trim(name), ' L2'
    if (err <= tol) then
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'pass'
    else
       write(*,'(1x,a,3x,f12.5,3x,f12.5,3x,a)') trim(name), err, tol, 'FAIL'
    endif
    call checkval(err, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
 enddo

 call restore_gauge()

end subroutine test_awa_gauge_wave_table

!-----------------------------------------------------------------------
!+
!  Long gauge-wave robustness: evolve for many light crossings and check
!  that every formulation stays finite with an L2 error that does not grow
!  unboundedly relative to the one-crossing error.
!
!  Default is 10 crossings (unit-test budget). Set NR_AWA_NCROSS to request
!  more (e.g. 1000 for an overnight robustness run); see docs/awa_comparison.md
!  and scripts/run_awa_long.sh.
!+
!-----------------------------------------------------------------------
subroutine test_awa_gauge_wave_long(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: err_short, err_long, growth, tol, t_long
 integer :: iform, ierr, nfail(1), ncross, nx
 character(len=32) :: name, env
 character(len=96) :: label, msg

 call set_harmonic_gauge()
 ncross = 10
 call get_environment_variable('NR_AWA_NCROSS', env)
 if (len_trim(env) > 0) then
    read(env, *, iostat=ierr) ncross
    if (ierr /= 0 .or. ncross < 1) ncross = 10
 endif
 nx = 16
 t_long = real(ncross, dp) * awa_crossing_time

 write(*,'(/,a,i0,a)') ' AwA gauge-wave long run (', ncross, &
      ' crossings, nx=16, A=0.01, harmonic slicing)'
 write(*,'(a)') ' formulation | L2(1 cross) | L2(long) | growth | status'
 write(*,'(a)') ' ------------+-------------+----------+--------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call gauge_wave_error(trim(name), nx, awa_crossing_time, err_short)
    call gauge_wave_error(trim(name), nx, t_long, err_long)
    if (err_short > 0._dp) then
       growth = err_long / err_short
    else
       growth = huge(1._dp)
    endif
    ! allow secular growth of a few times over many crossings; blow-ups fail
    tol = 20._dp
    if (err_long == err_long .and. abs(err_long) < huge(1._dp) .and. growth <= tol) then
       write(*,'(1x,a,3x,es11.3,3x,es10.3,3x,f6.2,3x,a)') trim(name), err_short, err_long, growth, 'pass'
    else
       write(*,'(1x,a,3x,es11.3,3x,es10.3,3x,f6.2,3x,a)') trim(name), err_short, err_long, growth, 'FAIL'
    endif
    write(label, '(a,a,a)') 'awa gauge wave long ', trim(name), ' bounded growth'
    write(msg, '(a,i0,a)') 'awa long (', ncross, ' crossings) finite'
    call checkval(merge(1._dp, 0._dp, err_long == err_long .and. abs(err_long) < 10._dp), &
         1._dp, 0._dp, nfail(1), trim(msg))
    call update_test_scores(ntests, nfail, npass)
    call checkval(growth, 0._dp, tol, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
 enddo

 call restore_gauge()

end subroutine test_awa_gauge_wave_long

!-----------------------------------------------------------------------
!+
!  Gauge wave with Kreiss-Oliger dissipation: the dissipation is O(dx^5)
!  for fd_order = 4, so the error still converges at 4th order (relative
!  tolerance on the error ratio 16 from nx = 16 to 32)
!+
!-----------------------------------------------------------------------
subroutine test_awa_gauge_wave_dissipation(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: err16, err32, saved_eps
 integer :: iform, ierr, nfail(1)
 character(len=32) :: name
 character(len=64) :: label

 call set_harmonic_gauge()
 saved_eps = eps_diss
 eps_diss = 0.1_dp
 write(*,'(/,a)') ' AwA gauge wave with KO dissipation (eps=0.1, t_final=0.5, fd_order=4)'
 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    call gauge_wave_error(trim(name), 16, 0.5_dp, err16)
    call gauge_wave_error(trim(name), 32, 0.5_dp, err32)
    write(*,'(1x,a,a,2es11.3,a,f7.2)') trim(name), ' L2(16,32) =', err16, err32, ' ratio =', err16/err32
    write(label, '(a,a,a)') 'awa gauge wave ', trim(name), ' dissipation 4th order'
    call checkval(err16/err32, 16._dp, 1.8d-2, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
 enddo
 eps_diss = saved_eps
 call restore_gauge()

end subroutine test_awa_gauge_wave_dissipation

!-----------------------------------------------------------------------
!+
!  Evolve the AwA gauge wave on an nx grid to t_final and return the
!  L2 error in g_xx
!+
!-----------------------------------------------------------------------
subroutine gauge_wave_error(name, nx, t_final, err)
 character(len=*), intent(in) :: name
 integer, intent(in) :: nx
 real(dp), intent(in) :: t_final
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), u_new(:,:,:,:)
 real(dp) :: t, dt

 call make_awa_mesh(mesh, u, nx=nx)
 call awa_init_gauge_wave(mesh, u, name, t=0._dp, amplitude=awa_amplitude, kx=awa_kx)
 call awa_prepare_mesh(mesh, u, name)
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
 err = awa_gauge_wave_l2_error(mesh, u, name, t_final, awa_amplitude, awa_kx, &
      ghg_metric=awa_formulation_is_ghg(name))
 deallocate(u_new, u)
 call mesh_cartesian_destroy(mesh)

end subroutine gauge_wave_error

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

 ! a uniform shift only relabels x, so the solution stays exact in harmonic
 ! slicing with the shift held fixed
 call set_harmonic_gauge()
 do iform = 0, awa_nformulations - 1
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
 call restore_gauge()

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
 character(len=32) :: saved_prescribed
 integer :: iform, ierr, nfail(1), nx
 character(len=32) :: name, label

 nx = 32
 t_final = 0.25_dp
 amp_lin = 1.d-4
 saved_prescribed = prescribed_lapse
 prescribed_lapse = 'none'
 call set_harmonic_gauge()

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

 call restore_gauge()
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
 write(*,'(a)') ' frozen lapse, one crossing (t=1)'
 write(*,'(a)') ' formulation | g_zz L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    lapse_gauge = 'frozen'
    prescribed_lapse = 'none'
    t_final = awa_crossing_time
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
 write(*,'(a)') ' domain [-0.5,0.5], k=2 pi; prescribed Gowdy lapse'
 write(*,'(a)') ' formulation | g_xx L2 error | threshold | status'
 write(*,'(a)') ' ------------+---------------+-----------+--------'

 do iform = 0, awa_nformulations - 1
    call awa_formulation_name(iform, name)
    call set_formulation(trim(name), ierr=ierr)
    lapse_gauge = 'prescribed'
    prescribed_lapse = 'gowdy'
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
!  Formulation-specific gauge-wave L2 tolerances (just above measured errors)
!+
!-----------------------------------------------------------------------
subroutine awa_gauge_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    tol = 8.9d-7
 case ('z4c')
    tol = 1.39d-6
 case ('ccz4')
    tol = 1.4d-6
 case ('ghg')
    tol = 7.4d-7
 case default
    tol = 1.65d-3
 end select

end subroutine awa_gauge_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Shifted gauge-wave L2 tolerances (just above measured errors)
!+
!-----------------------------------------------------------------------
subroutine awa_shifted_gauge_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    tol = 2.2d-7
 case ('z4c', 'ccz4')
    tol = 3.51d-7
 case ('ghg')
    tol = 4.6d-7
 case default
    tol = 2.2d-7
 end select

end subroutine awa_shifted_gauge_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Linearised gauge-wave L2 tolerances (just above measured errors)
!+
!-----------------------------------------------------------------------
subroutine awa_linearised_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    tol = 2.1d-9
 case ('z4c', 'ccz4')
    tol = 3.34d-9
 case ('ghg')
    tol = 4.4d-9
 case default
    tol = 6.2d-6
 end select

end subroutine awa_linearised_wave_tolerance

!-----------------------------------------------------------------------
!+
!  AwA linear-wave g_zz L2 tolerances (just above measured errors)
!+
!-----------------------------------------------------------------------
subroutine awa_linear_wave_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    tol = 3.8d-13
 case ('z4c', 'ccz4', 'ghg')
    tol = 3.7d-13
 case default
    tol = 1.2d-7
 end select

end subroutine awa_linear_wave_tolerance

!-----------------------------------------------------------------------
!+
!  Expanding Gowdy g_xx L2 tolerances (just above measured errors)
!+
!-----------------------------------------------------------------------
subroutine awa_gowdy_tolerance(formulation, tol)
 character(len=*), intent(in) :: formulation
 real(dp), intent(out) :: tol
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('ghg')
    tol = 2.54d-6
 case ('bssn')
    tol = 5.4d-6
 case ('z4c')
    tol = 2.29d-6
 case ('ccz4')
    tol = 1.6d-6
 case default
    tol = 0.060_dp
 end select

end subroutine awa_gowdy_tolerance

!-----------------------------------------------------------------------
!+
!  Periodic AwA mesh on [-0.5, 0.5) with formulation-sized state vector
!+
!-----------------------------------------------------------------------
!+
!  Harmonic slicing (d_t alpha = -alpha^2 K) with a frozen shift, for which
!  the AwA gauge waves are exact solutions; saves the current gauge settings
!+
!-----------------------------------------------------------------------
subroutine set_harmonic_gauge()

 saved_gauge_lapse = lapse_gauge
 saved_gauge_eta = bssn_eta
 saved_gauge_f = harmonic_f
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp
 bssn_eta = 0._dp

end subroutine set_harmonic_gauge

!-----------------------------------------------------------------------
!+
!  Restore the gauge settings saved by set_harmonic_gauge
!+
!-----------------------------------------------------------------------
subroutine restore_gauge()

 lapse_gauge = saved_gauge_lapse
 bssn_eta = saved_gauge_eta
 harmonic_f = saved_gauge_f

end subroutine restore_gauge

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
