!--------------------------------------------------------------------------!
! NR code — GHG evolution tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_ghg
!
! Tests for the 3+1 GHG backend via the evolve dispatcher.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_cartesian, nr_evolve, evolve_ghg, ghg_layout, spacetime_grid, nr_options, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints, &
      evolve_export_spacetime_grid
 use evolve_ghg, only: evolve_ghg_init_minkowski, evolve_ghg_init_gauge_wave
 use ghg_layout, only: ghg_nvar
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_deallocate
 use nr_options, only: eps_diss, fd_order, kappa1
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_ghg_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all GHG tests
!+
!-----------------------------------------------------------------------
subroutine test_ghg_all(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_eps, saved_k1
 integer :: saved_fd, ierr

 saved_eps = eps_diss
 saved_fd = fd_order
 saved_k1 = kappa1
 eps_diss = 0._dp
 fd_order = 4
 kappa1 = 0.02_dp

 write(*,'(/,a)') '--> testing GHG evolution'

 call set_formulation('ghg', ierr=ierr)
 call test_ghg_nvars(ntests, npass)
 call test_ghg_minkowski_stationary(ntests, npass)
 call test_ghg_minkowski_constraints(ntests, npass)
 call test_ghg_gauge_wave_init(ntests, npass)
 call test_ghg_export_minkowski(ntests, npass)

 eps_diss = saved_eps
 fd_order = saved_fd
 kappa1 = saved_k1
 call set_formulation('dummy', ierr=ierr)

end subroutine test_ghg_all

!-----------------------------------------------------------------------
!+
!  GHG has 20 evolved variables
!+
!-----------------------------------------------------------------------
subroutine test_ghg_nvars(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nv

 nv = evolve_nvars()
 call checkval(real(nv, kind=dp), real(ghg_nvar, kind=dp), 0._dp, nfail(1), 'ghg nvars')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_ghg_nvars

!-----------------------------------------------------------------------
!+
!  Minkowski harmonic gauge data has zero RHS
!+
!-----------------------------------------------------------------------
subroutine test_ghg_minkowski_stationary(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), dudt(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_ghg_mesh(mesh, u)
 call evolve_ghg_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 allocate(dudt, mold=u)
 call evolve_rhs(mesh, t, u, dudt)
 call checkval(maxval(abs(dudt)), 0._dp, 1.d-12, nfail(1), 'ghg minkowski rhs zero')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ghg_minkowski_stationary

!-----------------------------------------------------------------------
!+
!  Minkowski satisfies harmonic and ADM constraints
!+
!-----------------------------------------------------------------------
subroutine test_ghg_minkowski_constraints(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm
 integer :: nfail(1)

 call make_ghg_mesh(mesh, u)
 call evolve_ghg_init_minkowski(mesh, u)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 call checkval(cnorm, 0._dp, 1.d-12, nfail(1), 'ghg minkowski constraints')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ghg_minkowski_constraints

!-----------------------------------------------------------------------
!+
!  Gauge-wave IC is self-consistent: harmonic constraints small at t=0
!+
!-----------------------------------------------------------------------
subroutine test_ghg_gauge_wave_init(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t, cnorm, amplitude, kx
 integer :: nfail(1)

 amplitude = 0.01_dp
 ! Commensurate with the periodic nx=16, dx=0.5 box (L=8): k = 2*pi/L = pi/4
 kx = 3.141592653589793_dp / 4._dp
 call make_ghg_mesh(mesh, u, nx=16)
 call evolve_ghg_init_gauge_wave(mesh, u, t=0._dp, amplitude=amplitude, kx=kx)
 mesh%u = u
 t = 0._dp
 call evolve_constraints(mesh, t, u, cnorm)
 ! Commensurate k (2*pi/L): measured cnorm ~2.18e-3 at A=0.01
 call checkval(cnorm, 0._dp, 2.2d-6, nfail(1), 'ghg gauge wave constraints small')
 call update_test_scores(ntests, nfail, npass)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ghg_gauge_wave_init

!-----------------------------------------------------------------------
!+
!  Exported 4-metric is Minkowski for flat GHG data
!+
!-----------------------------------------------------------------------
subroutine test_ghg_export_minkowski(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: mesh
 type(spacetime_grid_type) :: grid
 real(dp), allocatable :: u(:,:,:,:)
 real(dp) :: t
 integer :: nfail(1)

 call make_ghg_mesh(mesh, u)
 call evolve_ghg_init_minkowski(mesh, u)
 t = 0._dp
 call evolve_export_spacetime_grid(mesh, t, u, grid)
 call checkval(grid%gcov(0, 0, 1, 1, 1), -1._dp, 1.d-12, nfail(1), 'ghg export gtt')
 call update_test_scores(ntests, nfail, npass)
 call checkval(grid%gcov(1, 1, 1, 1, 1), 1._dp, 1.d-12, nfail(1), 'ghg export gxx')
 call update_test_scores(ntests, nfail, npass)
 call spacetime_grid_deallocate(grid)
 call mesh_cartesian_destroy(mesh)

end subroutine test_ghg_export_minkowski

!-----------------------------------------------------------------------
!+
!  Small periodic mesh for GHG tests
!+
!-----------------------------------------------------------------------
subroutine make_ghg_mesh(mesh, u, nx)
 type(cartesian_mesh), intent(out) :: mesh
 real(dp), allocatable, intent(out) :: u(:,:,:,:)
 integer, intent(in), optional :: nx
 integer :: n, nv

 n = 8
 if (present(nx)) n = nx
 nv = evolve_nvars()
 call mesh_cartesian_init(mesh, nx=n, ny=n, nz=n, nghost=3, nvar=nv, &
      dx=0.5_dp, dy=0.5_dp, dz=0.5_dp, x0=0._dp, y0=0._dp, z0=0._dp)
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)

end subroutine make_ghg_mesh

end module test_ghg
