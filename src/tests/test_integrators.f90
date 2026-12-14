!--------------------------------------------------------------------------!
! NR code — time integrator unit tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_integrators
!
! Tests for explicit Runge-Kutta integrators on model ODEs.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, integrators, testutils
!
 use kinds, only: dp
 use integrators, only: rk3_ssp_step, rk4_step, cfl_timestep_3d
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_integrators_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all integrator unit tests
!+
!-----------------------------------------------------------------------
subroutine test_integrators_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 call test_rk4_exp_convergence(ntests, npass)
 call test_rk3_exp_convergence(ntests, npass)
 call test_cfl_timestep(ntests, npass)

end subroutine test_integrators_all

!-----------------------------------------------------------------------
!+
!  RHS for the model ODE dy/dt = y
!+
!-----------------------------------------------------------------------
subroutine rhs_exp(n, t, y, dydt)
 integer, intent(in) :: n
 real(dp), intent(in) :: t
 real(dp), intent(in) :: y(n)
 real(dp), intent(out) :: dydt(n)

 dydt(1) = y(1)

end subroutine rhs_exp

!-----------------------------------------------------------------------
!+
!  Integrate dy/dt = y to t_end and return |y - exp(t_end)|
!+
!-----------------------------------------------------------------------
function exp_ode_error(dt, t_end, use_rk3) result(err)
 real(dp), intent(in) :: dt, t_end
 logical, intent(in) :: use_rk3
 real(dp) :: err
 real(dp) :: y(1), ynew(1), t
 integer :: nstep, i

 y(1) = 1._dp
 t = 0._dp
 nstep = nint(t_end / dt)
 do i = 1, nstep
    if (use_rk3) then
       call rk3_ssp_step(1, t, dt, y, rhs_exp, ynew)
    else
       call rk4_step(1, t, dt, y, rhs_exp, ynew)
    endif
    y = ynew
    t = t + dt
 enddo
 err = abs(y(1) - exp(t_end))

end function exp_ode_error

!-----------------------------------------------------------------------
!+
!  RK4 error should scale as dt^4 when halving the timestep
!+
!-----------------------------------------------------------------------
subroutine test_rk4_exp_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: err_coarse, err_fine, ratio
 real(dp), parameter :: t_end = 1._dp

 write(*,'(/,a)') '--> testing RK4 order on exp(t) ODE'

 err_coarse = exp_ode_error(0.1_dp, t_end, use_rk3=.false.)
 err_fine = exp_ode_error(0.05_dp, t_end, use_rk3=.false.)
 if (err_fine > 0._dp) then
    ratio = err_coarse / err_fine
 else
    ratio = 0._dp
 endif
 ! checkval tol is relative fractional error in the measured convergence ratio
 call checkval(ratio, 16._dp, 4.7d-2, nfail(1), 'rk4 halves dt sixteenths err')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_rk4_exp_convergence

!-----------------------------------------------------------------------
!+
!  RK3-SSP error should scale as dt^3 when halving the timestep
!+
!-----------------------------------------------------------------------
subroutine test_rk3_exp_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: err_coarse, err_fine, ratio
 real(dp), parameter :: t_end = 1._dp

 write(*,'(/,a)') '--> testing RK3-SSP order on exp(t) ODE'

 err_coarse = exp_ode_error(0.1_dp, t_end, use_rk3=.true.)
 err_fine = exp_ode_error(0.05_dp, t_end, use_rk3=.true.)
 if (err_fine > 0._dp) then
    ratio = err_coarse / err_fine
 else
    ratio = 0._dp
 endif
 call checkval(ratio, 8._dp, 4.5d-2, nfail(1), 'rk3 halves dt eighths err')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_rk3_exp_convergence

!-----------------------------------------------------------------------
!+
!  CFL helper returns a positive timestep for sensible inputs
!+
!-----------------------------------------------------------------------
subroutine test_cfl_timestep(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: dt

 write(*,'(/,a)') '--> testing CFL timestep helper'

 dt = cfl_timestep_3d(c=1._dp, dx=0.1_dp, dy=0.1_dp, dz=0.1_dp, courant_number=0.5_dp)
 call checkval(dt, 0.028867513459481_dp, 1.2d-14, nfail(1), 'cfl dt positive')
 call update_test_scores(ntests, nfail, npass)

 dt = cfl_timestep_3d(c=2._dp, dx=0.05_dp, dy=0.05_dp, dz=0.05_dp, courant_number=0.4_dp)
 call checkval(dt, 0.005773502691896_dp, 5.5d-14, nfail(1), 'cfl dt value')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_cfl_timestep

end module test_integrators
