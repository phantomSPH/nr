!--------------------------------------------------------------------------!
! NR code — evolution dispatcher and spacetime-grid export tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_evolve
!
! Formulation-agnostic tests for the evolve dispatcher API.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, nr_evolve, nr_options, spacetime_grid, testutils, infile_utils, io
!
 use kinds, only: dp
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, get_formulation_name, evolve_nvars, evolve_rhs, &
      evolve_constraints, evolve_export_spacetime_grid, evolve_apply_options, iform_dummy
 use nr_options, only: evolve_formulation, fd_order, eps_diss, kappa1, kappa2, &
      write_options_evolve, read_options_evolve
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_deallocate
 use infile_utils, only: inopts, open_db_from_file, close_db
 use io, only: iwritein
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_evolve_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all evolution dispatcher tests
!+
!-----------------------------------------------------------------------
subroutine test_evolve_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing evolve dispatcher and spacetime-grid export'

 call test_evolve_set_formulation(ntests, npass)
 call test_evolve_unknown_formulation(ntests, npass)
 call test_evolve_infile_roundtrip(ntests, npass)
 call test_evolve_dummy_rhs(ntests, npass)
 call test_evolve_minkowski_export(ntests, npass)

end subroutine test_evolve_all

!-----------------------------------------------------------------------
!+
!  set_formulation and evolve_nvars for the dummy backend
!+
!-----------------------------------------------------------------------
subroutine test_evolve_set_formulation(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), ierr, nv
 character(len=32) :: name

 call set_formulation('dummy', ierr=ierr)
 if (ierr /= 0) then
    nfail(1) = 1
    call update_test_scores(ntests, nfail, npass)
    return
 endif
 name = get_formulation_name()
 if (trim(name) == 'dummy') then
    nfail(1) = 0
 else
    nfail(1) = 1
 endif
 call update_test_scores(ntests, nfail, npass)

 nv = evolve_nvars()
 call checkval(real(nv, kind=dp), 1._dp, 0._dp, nfail(1), 'dummy nvars')
 call update_test_scores(ntests, nfail, npass)

 call checkval(real(iform_dummy, kind=dp), 0._dp, 0._dp, nfail(1), 'iform_dummy id')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_evolve_set_formulation

!-----------------------------------------------------------------------
!+
!  Unknown formulation name returns ierr = 1 without stopping
!+
!-----------------------------------------------------------------------
subroutine test_evolve_unknown_formulation(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), ierr

 call set_formulation('not_a_scheme', ierr=ierr)
 if (ierr == 1) then
    nfail(1) = 0
 else
    nfail(1) = 1
 endif
 call update_test_scores(ntests, nfail, npass)

 call set_formulation('dummy', ierr=ierr)

end subroutine test_evolve_unknown_formulation

!-----------------------------------------------------------------------
!+
!  write_options_evolve / read_options_evolve round-trip
!+
!-----------------------------------------------------------------------
subroutine test_evolve_infile_roundtrip(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), ierr, nerr
 integer :: fd_saved
 real(dp) :: eps_saved, k1_saved, k2_saved
 character(len=32) :: form_saved
 type(inopts), allocatable :: db(:)
 character(len=*), parameter :: testfile = 'test_evolve.in'

 form_saved = evolve_formulation
 fd_saved = fd_order
 eps_saved = eps_diss
 k1_saved = kappa1
 k2_saved = kappa2

 evolve_formulation = 'dummy'
 fd_order = 4
 eps_diss = 0.12_dp
 kappa1 = 0.03_dp
 kappa2 = 0.01_dp

 open(unit=iwritein, file=testfile, status='replace', action='write')
 call write_options_evolve(iwritein)
 close(iwritein)

 call open_db_from_file(db, testfile, iwritein, ierr)
 if (ierr == 0) then
    evolve_formulation = 'bssn'
    fd_order = 2
    eps_diss = 0._dp
    kappa1 = 0._dp
    kappa2 = 0._dp

    nerr = 0
    call read_options_evolve(db, nerr)
    call close_db(db)

    if (nerr == 0) then
       if (trim(evolve_formulation) == 'dummy') then
          nfail(1) = 0
       else
          nfail(1) = 1
       endif
       call update_test_scores(ntests, nfail, npass)

       call checkval(real(fd_order, kind=dp), 4._dp, 0._dp, nfail(1), 'infile fd_order')
       call update_test_scores(ntests, nfail, npass)
       call checkval(eps_diss, 0.12_dp, 1.d-12, nfail(1), 'infile eps_diss')
       call update_test_scores(ntests, nfail, npass)
       call checkval(kappa1, 0.03_dp, 1.d-12, nfail(1), 'infile kappa1')
       call update_test_scores(ntests, nfail, npass)
       call checkval(kappa2, 0.01_dp, 1.d-12, nfail(1), 'infile kappa2')
       call update_test_scores(ntests, nfail, npass)

       call evolve_apply_options(ierr)
       call checkval(real(ierr, kind=dp), 0._dp, 0._dp, nfail(1), 'infile apply formulation')
       call update_test_scores(ntests, nfail, npass)
       if (trim(get_formulation_name()) == 'dummy') then
          nfail(1) = 0
       else
          nfail(1) = 1
       endif
       call update_test_scores(ntests, nfail, npass)
    else
       nfail(1) = 1
       call update_test_scores(ntests, nfail, npass)
    endif
 else
    nfail(1) = 1
    call update_test_scores(ntests, nfail, npass)
 endif

 evolve_formulation = form_saved
 fd_order = fd_saved
 eps_diss = eps_saved
 kappa1 = k1_saved
 kappa2 = k2_saved
 call set_formulation('dummy', ierr=ierr)

end subroutine test_evolve_infile_roundtrip

!-----------------------------------------------------------------------
!+
!  Dummy RHS is stationary (dudt = 0)
!+
!-----------------------------------------------------------------------
subroutine test_evolve_dummy_rhs(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: dudt(:,:,:,:)
 real(dp) :: cnorm, t
 integer :: nfail(1), ierr, nv

 call set_formulation('dummy', ierr=ierr)
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, 4, 4, 4, nghost=1, nvar=nv, dx=0.5_dp, dy=0.5_dp, dz=0.5_dp, &
      x0=-1._dp, y0=-1._dp, z0=-1._dp)
 call mesh%allocate_fields()
 mesh%u = 1._dp
 t = 0._dp
 allocate(dudt, mold=mesh%u)
 call evolve_rhs(mesh, t, mesh%u, dudt)
 call checkval(maxval(abs(dudt)), 0._dp, 1.d-14, nfail(1), 'dummy rhs zero')
 call update_test_scores(ntests, nfail, npass)
 call evolve_constraints(mesh, t, mesh%u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-14, nfail(1), 'dummy constraints zero')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_evolve_dummy_rhs

!-----------------------------------------------------------------------
!+
!  Minkowski export matches Phantom metric_et_utils array layout
!+
!-----------------------------------------------------------------------
subroutine test_evolve_minkowski_export(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 type(spacetime_grid_type) :: grid
 real(dp) :: t
 integer :: nfail(1), ierr, nv
 real(dp) :: gdiag(4)

 call set_formulation('dummy', ierr=ierr)
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, 3, 2, 4, nghost=1, nvar=nv, dx=0.25_dp, dy=0.5_dp, dz=1._dp, &
      x0=0._dp, y0=-0.5_dp, z0=1._dp)
 call mesh%allocate_fields()
 mesh%u = 0._dp
 t = 0._dp
 call evolve_export_spacetime_grid(mesh, t, mesh%u, grid)

 if (grid%is_allocated .and. grid%nx == mesh%nx .and. grid%ny == mesh%ny .and. grid%nz == mesh%nz) then
    nfail(1) = 0
 else
    nfail(1) = 1
 endif
 call update_test_scores(ntests, nfail, npass)

 call checkval(grid%dx(1), mesh%dx, 1.d-14, nfail(1), 'grid dx')
 call update_test_scores(ntests, nfail, npass)
 call checkval(grid%origin(1), mesh%x0, 1.d-14, nfail(1), 'grid origin x')
 call update_test_scores(ntests, nfail, npass)

 gdiag = [grid%gcov(0, 0, 1, 1, 1), grid%gcov(1, 1, 1, 1, 1), &
      grid%gcov(2, 2, 1, 1, 1), grid%gcov(3, 3, 1, 1, 1)]
 call checkval(gdiag(1), -1._dp, 1.d-14, nfail(1), 'gcov tt')
 call update_test_scores(ntests, nfail, npass)
 call checkval(gdiag(2), 1._dp, 1.d-14, nfail(1), 'gcov xx')
 call update_test_scores(ntests, nfail, npass)
 call checkval(gdiag(3), 1._dp, 1.d-14, nfail(1), 'gcov yy')
 call update_test_scores(ntests, nfail, npass)
 call checkval(gdiag(4), 1._dp, 1.d-14, nfail(1), 'gcov zz')
 call update_test_scores(ntests, nfail, npass)

 call checkval(grid%gcon(0, 0, 2, 1, 3), -1._dp, 1.d-14, nfail(1), 'gcon tt interior')
 call update_test_scores(ntests, nfail, npass)
 call checkval(grid%sqrtg(3, 2, 4), 1._dp, 1.d-14, nfail(1), 'sqrtg minkowski')
 call update_test_scores(ntests, nfail, npass)
 call checkval(maxval(abs(grid%metricderivs)), 0._dp, 1.d-14, nfail(1), 'metricderivs zero')
 call update_test_scores(ntests, nfail, npass)

 call spacetime_grid_deallocate(grid)
 call mesh_cartesian_destroy(mesh)

end subroutine test_evolve_minkowski_export

end module test_evolve
