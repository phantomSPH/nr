!--------------------------------------------------------------------------!
! NR code: unit tests                                                      !
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_constraints
!
! Unit tests of the constraint solver for initial data with matter:
! the homogeneous (FLRW) limit, and strongly inhomogeneous, moving dust
! for which the discrete Hamiltonian and momentum constraints must be
! satisfied to the solver tolerance
!
 use kinds, only: dp
 use constraint_solver, only: solve_constraints, islice_cmc, islice_long
 use testutils, only: checkval, update_test_scores
 implicit none

 real(dp), parameter :: pi = acos(-1._dp)

 public :: test_constraints_all

 private

contains

!----------------------------------------------------------------
!+
!  run all constraint solver tests
!+
!----------------------------------------------------------------
subroutine test_constraints_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing constraint solver for initial data'
 call test_solve_flrw(ntests, npass)
 call test_solve_nonlinear(ntests, npass)

end subroutine test_constraints_all

!----------------------------------------------------------------
!+
!  homogeneous dust at rest: chi = 1, K_ij = (K/3) delta_ij with
!  K^2 = 24 pi D, at the first evaluation
!+
!----------------------------------------------------------------
subroutine test_solve_flrw(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 8
 real(dp), allocatable :: dens(:,:,:), mom(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), alpha(:,:,:)
 real(dp) :: kmean, hrel, mrel, d0
 integer :: niter, ierr, nfail(3)

 call alloc_fields(n, dens, mom, g3, kij, alpha)
 d0 = 13.3_dp
 dens = d0
 mom = 0._dp
 call solve_constraints([n, n, n], [1._dp, 1._dp, 1._dp]/n, [0._dp, 0._dp, 0._dp], 4, islice_long, dens, mom, &
      1.e-12_dp, 20, alpha, g3, kij, kmean, niter, hrel, mrel, ierr)
 call checkval(kmean, -sqrt(24._dp*pi*d0), 5.e-15_dp, nfail(1), 'constraint solve flrw K')
 call checkval(maxval(abs(g3(1, 1, :, :, :) - 1._dp)), 0._dp, 1.e-15_dp, nfail(2), 'constraint solve flrw metric')
 call checkval(niter, 1, 0, nfail(3), 'constraint solve flrw iterations')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_solve_flrw

!----------------------------------------------------------------
!+
!  dust with density contrast 0.5 and velocities ~0.1 c in 3D: the
!  discrete constraints converge to the tolerance (the contraction per
!  iteration is ~0.6 here, since the linearisation is about flat space)
!+
!----------------------------------------------------------------
subroutine test_solve_nonlinear(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 real(dp), allocatable :: dens(:,:,:), mom(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), alpha(:,:,:)
 real(dp) :: kmean, hrel, mrel, x, y, z, tpi, d0
 integer :: niter, ierr, nfail(4), i, j, k, islice
 ! iterations measured for each slicing (cmc, longitudinal)
 integer, parameter :: niter_expected(0:1) = [43, 49]
 character(len=4) :: label

 call alloc_fields(n, dens, mom, g3, kij, alpha)
 tpi = 2._dp*pi
 d0 = 13.3_dp
 do k = 1, n
    do j = 1, n
       do i = 1, n
          x = (i - 1._dp)/n
          y = (j - 1._dp)/n
          z = (k - 1._dp)/n
          dens(i, j, k) = d0*(1._dp + 0.5_dp*sin(tpi*x)*cos(tpi*y) + 0.2_dp*sin(2._dp*tpi*z))
          ! momenta P_i = D u_i with zero total momentum
          mom(1, i, j, k) = d0*0.1_dp*sin(tpi*y + 0.3_dp)
          mom(2, i, j, k) = d0*0.1_dp*cos(tpi*z)*sin(tpi*x)
          mom(3, i, j, k) = d0*0.05_dp*sin(2._dp*tpi*x + tpi*y)
       enddo
    enddo
 enddo
 do islice = islice_cmc, islice_long
    label = merge('cmc ', 'long', islice == islice_cmc)
    call solve_constraints([n, n, n], [1._dp, 1._dp, 1._dp]/n, [0._dp, 0._dp, 0._dp], 4, islice, dens, mom, &
         1.e-10_dp, 80, alpha, g3, kij, kmean, niter, hrel, mrel, ierr)
    write(*,'(3a,i0,2(a,es10.3))') '   nonlinear dust (',label,'): iterations = ', niter, &
         ' H/16 pi E = ', hrel, ' |M|/8 pi |P| = ', mrel
    call checkval(ierr, 0, 0, nfail(1), 'constraint solve nonlinear '//label//' converged')
    call checkval(hrel, 0._dp, 1.e-10_dp, nfail(2), 'constraint solve nonlinear '//label//' hamiltonian')
    call checkval(mrel, 0._dp, 1.e-10_dp, nfail(3), 'constraint solve nonlinear '//label//' momentum')
    call checkval(niter, niter_expected(islice), 2, nfail(4), 'constraint solve nonlinear '//label//' iterations')
    call update_test_scores(ntests, nfail, npass)
 enddo

end subroutine test_solve_nonlinear

!----------------------------------------------------------------
!+
!  allocate the input and output fields on an n^3 grid
!+
!----------------------------------------------------------------
subroutine alloc_fields(n, dens, mom, g3, kij, alpha)
 integer, intent(in) :: n
 real(dp), allocatable, intent(out) :: dens(:,:,:), mom(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), alpha(:,:,:)

 allocate(dens(n, n, n), mom(3, n, n, n), g3(3, 3, n, n, n), kij(3, 3, n, n, n), alpha(n, n, n))

end subroutine alloc_fields

end module test_constraints
