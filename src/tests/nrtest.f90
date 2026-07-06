!--------------------------------------------------------------------------!
! NR code — unit test driver (Stage 0)
!--------------------------------------------------------------------------!
program nrtest
!
! Run NR unit tests (Stage 0).
!
! :References: None
!
! :Owner: NR developers
!
! :Usage: nrtest [no arguments]
!
! :Dependencies: io, mpiutils, test_stage0
!
 use mpiutils, only: init_mpi, finalise_mpi
 use io, only: id, nprocs, set_io_unit_numbers
 use test_stage0, only: test_stage0_all
 implicit none
 integer :: ntests, npass, nfail

 ntests = 0
 npass  = 0
 nfail  = 0

 call init_mpi(id, nprocs)
 call set_io_unit_numbers

 write(*,'(/,a,/)') ' NR STAGE 0 UNIT TESTS '

 call test_stage0_all(ntests, npass)
 nfail = ntests - npass

 write(*,'(/,a,i0,a,i0,a)') ' RESULTS: ', npass, ' of ', ntests, ' tests passed'

 call finalise_mpi()

 if (ntests > 0 .and. nfail > 0) stop 666

end program nrtest
