!--------------------------------------------------------------------------!
! NR code — unit test driver
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
program nrtest
!
! Run NR unit tests.
!
! :References: None
!
! :Owner: NR developers
!
! :Usage: nrtest [admtt|elliptic]
!   with no arguments all tests are run except those of the reduced
!   Hamiltonian in the ADM-TT gauge, which take tens of minutes and are
!   run by 'admtt'; 'elliptic' runs the tests of the elliptic solver alone
!
! :Dependencies: io, mpiutils, test_bootstrap, test_mesh, test_fd, test_integrators, test_wave, test_evolve
!
 use mpiutils, only: init_mpi, finalise_mpi
 use io, only: id, nprocs, set_io_unit_numbers
 use test_bootstrap, only: test_bootstrap_all
 use test_mesh, only: test_mesh_all
 use test_bc, only: test_bc_all
 use test_fd, only: test_fd_all
 use test_integrators, only: test_integrators_all
 use test_wave, only: test_wave_all
 use test_geometry, only: test_geometry_all
 use test_evolve, only: test_evolve_all
 use test_bssn, only: test_bssn_all
 use test_z4, only: test_z4_all
 use test_ghg, only: test_ghg_all
 use test_awa, only: test_awa_all
 use test_bh, only: test_bh_all
 use test_flrw, only: test_flrw_all
 use test_constraints, only: test_constraints_all
 use test_amr, only: test_amr_all
 use test_elliptic, only: test_elliptic_all
 use test_ttfield, only: test_ttfield_all
 use test_admtt, only: test_admtt_all
 implicit none
 integer :: ntests, npass, nfail
 character(len=32) :: which

 ntests = 0
 npass  = 0
 nfail  = 0

 call init_mpi(id, nprocs)
 call set_io_unit_numbers

 write(*,'(/,a,/)') ' NR UNIT TESTS '

 which = ' '
 if (command_argument_count() >= 1) call get_command_argument(1, which)
 if (trim(which) == 'admtt') then
    call test_admtt_all(ntests, npass)
 elseif (trim(which) == 'elliptic') then
    call test_elliptic_all(ntests, npass)
 else
    call test_bootstrap_all(ntests, npass)
    call test_mesh_all(ntests, npass)
    call test_bc_all(ntests, npass)
    call test_fd_all(ntests, npass)
    call test_integrators_all(ntests, npass)
    call test_wave_all(ntests, npass)
    call test_geometry_all(ntests, npass)
    call test_evolve_all(ntests, npass)
    call test_bssn_all(ntests, npass)
    call test_z4_all(ntests, npass)
    call test_ghg_all(ntests, npass)
    call test_awa_all(ntests, npass)
    call test_bh_all(ntests, npass)
    call test_flrw_all(ntests, npass)
    call test_constraints_all(ntests, npass)
    call test_amr_all(ntests, npass)
    call test_elliptic_all(ntests, npass)
    call test_ttfield_all(ntests, npass)
 endif
 nfail = ntests - npass

 write(*,'(/,a,i0,a,i0,a)') ' RESULTS: ', npass, ' of ', ntests, ' tests passed'

 call finalise_mpi()

 if (ntests > 0 .and. nfail > 0) stop 666

end program nrtest
