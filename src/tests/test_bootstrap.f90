!--------------------------------------------------------------------------!
! NR code — bootstrap / skeleton unit tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_bootstrap
!
! Tests for project skeleton, Phantom testutils/infile_utils, and Fortran/C link.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: add_dp, infile_utils, io, testutils
!
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_bootstrap_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all bootstrap unit tests
!+
!-----------------------------------------------------------------------
subroutine test_bootstrap_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 call test_add_dp(ntests, npass)
 call test_checkval(ntests, npass)
 call test_infile(ntests, npass)

end subroutine test_bootstrap_all

!-----------------------------------------------------------------------
!+
!  Fortran and C double-precision add
!+
!-----------------------------------------------------------------------
subroutine test_add_dp(ntests, npass)
 use add_dp, only: add_dp_fortran, add_dp_via_c
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(kind=8) :: a, b, c_fort, c_c

 write(*,'(/,a)') '--> testing Fortran/C mixed link (add_dp)'
 a = 1.5d0
 b = 2.25d0
 c_fort = add_dp_fortran(a, b)
 c_c = add_dp_via_c(a, b)
 call checkval(c_fort, 3.75d0, 1.d-14, nfail(1), 'add_dp Fortran')
 call update_test_scores(ntests, nfail, npass)
 call checkval(c_c, 3.75d0, 1.d-14, nfail(1), 'add_dp C via bind(c)')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_add_dp

!-----------------------------------------------------------------------
!+
!  Phantom testutils checkval pass and fail
!+
!-----------------------------------------------------------------------
subroutine test_checkval(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)

 write(*,'(/,a)') '--> testing Phantom testutils (checkval)'
 call checkval(1.d0, 1.d0, 1.d-12, nfail(1), 'checkval pass')
 call update_test_scores(ntests, nfail, npass)
 call checkval(1.d0, 2.d0, 1.d-12, nfail(1), 'checkval fail (expected)')
 if (nfail(1) == 0) then
    nfail(1) = 1
 else
    nfail(1) = 0
 endif
 call update_test_scores(ntests, nfail, npass)

end subroutine test_checkval

!-----------------------------------------------------------------------
!+
!  Phantom infile_utils write_inopt / read_inopt round-trip
!+
!-----------------------------------------------------------------------
subroutine test_infile(ntests, npass)
 use infile_utils, only: inopts, write_inopt, read_inopt, open_db_from_file, close_db
 use io, only: set_io_unit_numbers, iwritein
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), ierr, nerr
 integer :: ival, ival_read
 real(kind=8) :: rval, rval_read
 logical :: lval, lval_read
 character(len=120) :: sval, sval_read
 type(inopts), allocatable :: db(:)
 character(len=*), parameter :: testfile = 'test_bootstrap.in'

 write(*,'(/,a)') '--> testing Phantom infile_utils (write/read round-trip)'
 call set_io_unit_numbers

 ival = 42
 rval = 3.141592653589793d0
 lval = .true.
 sval = 'bssn'

 open(unit=iwritein, file=testfile, status='replace', action='write')
 call write_inopt(ival, 'itest', 'test integer option', iwritein)
 call write_inopt(rval, 'rtest', 'test real option', iwritein)
 call write_inopt(lval, 'ltest', 'test logical option', iwritein)
 call write_inopt(sval, 'stest', 'test string option', iwritein)
 close(iwritein)

 call open_db_from_file(db, testfile, iwritein, ierr)
 if (ierr /= 0) then
    write(*,'(a)') ' ERROR opening infile database'
    nfail(1) = 1
    call update_test_scores(ntests, nfail, npass)
    return
 endif

 nerr = 0
 call read_inopt(ival_read, 'itest', db, errcount=nerr)
 call read_inopt(rval_read, 'rtest', db, errcount=nerr)
 call read_inopt(lval_read, 'ltest', db, errcount=nerr)
 call read_inopt(sval_read, 'stest', db, errcount=nerr)
 call close_db(db)

 if (nerr /= 0) then
    write(*,'(a,i0)') ' ERROR reading infile options, nerr=', nerr
    nfail(1) = 1
    call update_test_scores(ntests, nfail, npass)
    return
 endif

 call checkval(real(ival_read, kind=8), real(ival, kind=8), 0.d0, nfail(1), 'infile integer')
 call update_test_scores(ntests, nfail, npass)
 call checkval(rval_read, rval, 1.3d-9, nfail(1), 'infile real')
 call update_test_scores(ntests, nfail, npass)
 if (lval_read .eqv. lval) then
    nfail(1) = 0
 else
    nfail(1) = 1
 endif
 call update_test_scores(ntests, nfail, npass)
 if (trim(sval_read) == trim(sval)) then
    nfail(1) = 0
 else
    nfail(1) = 1
    write(*,'(a,a,a)') ' string mismatch: got "', trim(sval_read), '"'
 endif
 call update_test_scores(ntests, nfail, npass)

end subroutine test_infile

end module test_bootstrap
