!--------------------------------------------------------------------------!
! NR code — outer boundary condition unit tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_bc
!
! Tests for Sommerfeld and analytic outer boundary ghost filling.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, boundary_conditions, evolve_conformal,
!                 scalar_wave, options, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_sommerfeld, bc_periodic, mesh_interior_limits
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use boundary_conditions, only: bc_clear, bc_set_analytic, bc_set_time
 use evolve_conformal, only: conformal_schwarzschild_at, conformal_register_schwarzschild_bc
 use conformal_layout, only: ivar_chi, ivar_alpha, conformal_nvars, iconf_bssn
 use scalar_wave, only: scalar_wave_nvars, scalar_wave_register_sommerfeld_bc, &
      scalar_wave_clear_bc, ivar_phi, ivar_pi
 use nr_options, only: fd_order
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_bc_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all boundary-condition tests
!+
!-----------------------------------------------------------------------
subroutine test_bc_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing outer boundary conditions'
 call test_bc_schwarzschild_analytic_ghost(ntests, npass)
 call test_bc_sommerfeld_scalar_extrap(ntests, npass)

end subroutine test_bc_all

!-----------------------------------------------------------------------
!+
!  Schwarzschild analytic profile fills a Sommerfeld x-face ghost
!+
!-----------------------------------------------------------------------
subroutine test_bc_schwarzschild_analytic_ghost(ntests, npass)
 type(cartesian_mesh) :: mesh
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: x, y, z, expected, got

 call mesh_cartesian_init(mesh, nx=8, ny=8, nz=8, nghost=2, nvar=conformal_nvars(iconf_bssn), &
      dx=1._dp, dy=1._dp, dz=1._dp, x0=-4._dp, y0=-4._dp, z0=-4._dp, &
      bc_x=bc_sommerfeld, bc_y=bc_sommerfeld, bc_z=bc_sommerfeld)
 call mesh%allocate_fields()
 call conformal_register_schwarzschild_bc()
 call bc_set_time(0._dp)
 call mesh%fill_ghosts()

 call mesh%coord(0, 4, 4, x, y, z)
 call conformal_schwarzschild_at(x, y, z, ivar_chi, expected)
 got = mesh%u(0, 4, 4, ivar_chi)
 call checkval(got, expected, 1.d-14, nfail(1), 'bc schwarzschild chi ghost analytic')
 call update_test_scores(ntests, nfail, npass)

 call mesh%coord(mesh%nx + 1, 4, 4, x, y, z)
 call conformal_schwarzschild_at(x, y, z, ivar_alpha, expected)
 got = mesh%u(mesh%nx + 1, 4, 4, ivar_alpha)
 call checkval(got, expected, 1.d-14, nfail(1), 'bc schwarzschild alpha ghost analytic')
 call update_test_scores(ntests, nfail, npass)

 call bc_clear()
 call mesh_cartesian_destroy(mesh)

end subroutine test_bc_schwarzschild_analytic_ghost

!-----------------------------------------------------------------------
!+
!  Sommerfeld extrapolation on a 1D-like x strip matches the characteristic
!  relation for an outgoing right-going wave
!+
!-----------------------------------------------------------------------
subroutine test_bc_sommerfeld_scalar_extrap(ntests, npass)
 type(cartesian_mesh) :: mesh
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: dx, phi_i, pi_i, phi_g, pi_g

 dx = 0.25_dp
 call mesh_cartesian_init(mesh, nx=16, ny=4, nz=4, nghost=2, nvar=scalar_wave_nvars(), &
      dx=dx, dy=1._dp, dz=1._dp, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_sommerfeld, bc_y=bc_periodic, bc_z=bc_periodic)
 call mesh%allocate_fields()
 mesh%u = 0._dp
 phi_i = 0.5_dp
 pi_i = 0.1_dp
 mesh%u(mesh%nx, 2, 2, ivar_phi) = phi_i
 mesh%u(mesh%nx, 2, 2, ivar_pi) = pi_i

 call scalar_wave_register_sommerfeld_bc(c=1._dp)
 call mesh%fill_ghosts()

 phi_g = mesh%u(mesh%nx + 1, 2, 2, ivar_phi)
 pi_g = mesh%u(mesh%nx + 1, 2, 2, ivar_pi)
 call checkval(phi_g, phi_i - dx*pi_i, 1.d-14, nfail(1), 'bc sommerfeld phi right face')
 call update_test_scores(ntests, nfail, npass)
 call checkval(pi_g, pi_i, 1.d-14, nfail(1), 'bc sommerfeld pi right face')
 call update_test_scores(ntests, nfail, npass)

 call scalar_wave_clear_bc()
 call mesh_cartesian_destroy(mesh)

end subroutine test_bc_sommerfeld_scalar_extrap

end module test_bc
