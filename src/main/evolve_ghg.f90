!--------------------------------------------------------------------------!
! NR code — 3+1 generalized harmonic gauge (GHG) evolution
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module evolve_ghg
!
! 3+1 generalized harmonic evolution (Brown 2011) with matter sources and a
! flat background connection. The pointwise RHS and constraints are the
! generated C kernels (scripts/emit_ghg_rhs.py). The shift is harmonic; the
! lapse follows lapse_gauge through the gauge source H_perp.
! Spatial derivatives use fd_operators at nr_options%fd_order.
!
! :References: Brown, Phys. Rev. D 84, 124012 (2011)
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, kappa1, lapse_gauge, harmonic_f
!
! :Dependencies: kinds, mesh_base, fd_operators, dissipation, ghg_layout, ghg_c,
!                 matter_source, metric_analytic, geom_c, spacetime_grid, nr_options,
!                 gauge_prescribed, boundary_conditions
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_hessian
 use dissipation, only: dissipation_ko_rate
 use ghg_layout
 use matter_source, only: point_matter
 use matrix_utils, only: invert_sym3
 use ghg_c, only: ghg_rhs_point, ghg_constraints_point
 use metric_analytic, only: metric_schwarzschild_gcov, metric_brill_lindquist_gcov, &
      metric_brill_lindquist_psi
 use geom_c, only: geom_inverse_metric
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_allocate, spacetime_grid_sqrt_det
 use nr_options, only: fd_order, eps_diss, kappa1, lapse_gauge_id, lapse_id_prescribed, harmonic_f
 use gauge_prescribed, only: fill_prescribed_lapse_rate
 use boundary_conditions, only: bc_set_analytic
 implicit none

 public :: evolve_ghg_nvars
 public :: evolve_ghg_init_minkowski
 public :: evolve_ghg_init_gauge_wave
 public :: evolve_ghg_init_schwarzschild
 public :: evolve_ghg_schwarzschild_at
 public :: evolve_ghg_register_schwarzschild_bc
 public :: evolve_ghg_init_brill_lindquist
 public :: evolve_ghg_brill_lindquist_at
 public :: evolve_ghg_register_brill_lindquist_bc
 public :: evolve_ghg_sync_auxiliary
 public :: evolve_ghg_rhs
 public :: evolve_ghg_constraints
 public :: evolve_ghg_to_adm
 public :: evolve_ghg_from_adm
 public :: evolve_ghg_export_spacetime_grid
 public :: evolve_ghg_max_expansion

 private

contains

!----------------------------------------------------------------
!+
!  Number of GHG evolved variables
!+
!----------------------------------------------------------------
integer function evolve_ghg_nvars()
 evolve_ghg_nvars = ghg_nvar
end function evolve_ghg_nvars

!----------------------------------------------------------------
!+
!  Flat Minkowski in harmonic gauge on the mesh interior
!+
!----------------------------------------------------------------
subroutine evolve_ghg_init_minkowski(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ivar_gxx) = 1._dp
          u(i, j, k, ivar_gyy) = 1._dp
          u(i, j, k, ivar_gzz) = 1._dp
          u(i, j, k, ivar_alpha) = 1._dp
       enddo
    enddo
 enddo

end subroutine evolve_ghg_init_minkowski

!----------------------------------------------------------------
!+
!  Travelling gauge-wave initial data (Apples-with-Apples style):
!  g_xx = 1 + A sin(k(x-t)), flat in y,z; alpha=1, beta=0;
!  K_xx and pi=-K set from dt g_xx = -2 alpha K_xx; rho from C^i=0.
!+
!----------------------------------------------------------------
subroutine evolve_ghg_init_gauge_wave(mesh, u, t, amplitude, kx)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in) :: t, amplitude, kx
 real(dp) :: x, y, z, phase, h, Kxx, dgxx
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 call evolve_ghg_init_minkowski(mesh, u)

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          phase = kx * (x - t)
          h = amplitude * sin(phase)
          ! AwA gauge wave: ds^2 = -H dt^2 + H dx^2 + dy^2 + dz^2 with H = 1 + h,
          ! so alpha = sqrt(H) and K_xx = -d_t g_xx / (2 alpha)
          Kxx = 0.5_dp * amplitude * kx * cos(phase) / sqrt(1._dp + h)

          u(i, j, k, ivar_gxx) = 1._dp + h
          u(i, j, k, ivar_Kxx) = Kxx
          u(i, j, k, ivar_alpha) = sqrt(1._dp + h)

          ! pi = -K and rho^x = Gamma^x = g^xx g^xx d_x g_xx / 2, so that C_perp = C^i = 0
          dgxx = amplitude * kx * cos(phase)
          u(i, j, k, ivar_pi) = -Kxx / (1._dp + h)
          u(i, j, k, ivar_rhox) = 0.5_dp * dgxx / (1._dp + h)**2
       enddo
    enddo
 enddo

end subroutine evolve_ghg_init_gauge_wave

!----------------------------------------------------------------
!+
!  Stationary isotropic Schwarzschild GHG data (M=2)
!+
!  Moment-of-time-symmetry puncture data: K_ij=0 so pi=-K=0; rho^i is
!  set to the contracted Christoffel Gamma^i of the (conformally flat)
!  physical 3-metric so the harmonic constraint C^i=-rho^i+Gamma^i
!  vanishes identically. Shift beta=0 (frozen shift is imposed by the
!  caller for the static-puncture long-run benchmark).
!+
!----------------------------------------------------------------
subroutine evolve_ghg_init_schwarzschild(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp) :: x, y, z
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          do iv = 1, ghg_nvar
             call evolve_ghg_schwarzschild_at(x, y, z, iv, u(i, j, k, iv))
          enddo
       enddo
    enddo
 enddo

end subroutine evolve_ghg_init_schwarzschild

!----------------------------------------------------------------
!+
!  Single GHG variable of stationary isotropic Schwarzschild (M=2)
!  at a Cartesian point (mesh init and analytic outer BC)
!+
!----------------------------------------------------------------
subroutine evolve_ghg_schwarzschild_at(x, y, z, ivar, val)
 real(dp), intent(in) :: x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: r, psi, alpha, psi5, gcov(0:3, 0:3), Gam(3)

 r = sqrt(x*x + y*y + z*z)
 if (r < 1.d-12) r = 1.d-12

 call metric_schwarzschild_gcov(x, y, z, gcov)
 psi = gcov(1, 1)**0.25_dp
 alpha = sqrt(max(-gcov(0, 0), 0._dp))
 psi5 = psi**5

 ! Gamma^k = -2*d(psi)/dx^k / psi^5; d(psi)/dx^k = -x^k/r^3 for psi=1+m/(2r), m=2
 Gam(1) = 2._dp * x / (r*r*r * psi5)
 Gam(2) = 2._dp * y / (r*r*r * psi5)
 Gam(3) = 2._dp * z / (r*r*r * psi5)

 select case (ivar)
 case (ivar_gxx, ivar_gyy, ivar_gzz)
    val = gcov(1, 1)
 case (ivar_alpha)
    val = alpha
 case (ivar_rhox)
    val = Gam(1)
 case (ivar_rhoy)
    val = Gam(2)
 case (ivar_rhoz)
    val = Gam(3)
 case default
    ! gxy, gxz, gyz, all K_ij, beta, pi vanish for static time-symmetric data
    val = 0._dp
 end select

end subroutine evolve_ghg_schwarzschild_at

!----------------------------------------------------------------
!+
!  Register Schwarzschild analytic outer BC for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine evolve_ghg_register_schwarzschild_bc()
 call bc_set_analytic(bc_ghg_schwarzschild_profile)
end subroutine evolve_ghg_register_schwarzschild_bc

!----------------------------------------------------------------
!+
!  Analytic boundary profile callback for boundary_conditions
!+
!----------------------------------------------------------------
subroutine bc_ghg_schwarzschild_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val

 call evolve_ghg_schwarzschild_at(x, y, z, ivar, val)

end subroutine bc_ghg_schwarzschild_profile

!----------------------------------------------------------------
!+
!  Time-symmetric Brill-Lindquist GHG data (two equal punctures)
!+
!----------------------------------------------------------------
subroutine evolve_ghg_init_brill_lindquist(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp) :: x, y, z
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          do iv = 1, ghg_nvar
             call evolve_ghg_brill_lindquist_at(x, y, z, iv, u(i, j, k, iv))
          enddo
       enddo
    enddo
 enddo

end subroutine evolve_ghg_init_brill_lindquist

!----------------------------------------------------------------
!+
!  Single GHG variable of Brill-Lindquist data at a Cartesian point
!+
!----------------------------------------------------------------
subroutine evolve_ghg_brill_lindquist_at(x, y, z, ivar, val)
 real(dp), intent(in) :: x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: psi, alpha, psi5, gcov(0:3, 0:3), dpsi(3), Gam(3)

 call metric_brill_lindquist_gcov(x, y, z, gcov)
 call metric_brill_lindquist_psi(x, y, z, psi, dpsi)
 alpha = sqrt(max(-gcov(0, 0), 0._dp))
 psi5 = psi**5
 ! Gamma^i = -2 d_i psi / psi^5 for gamma_ij = psi^4 delta_ij
 Gam = -2._dp * dpsi / psi5

 select case (ivar)
 case (ivar_gxx, ivar_gyy, ivar_gzz)
    val = gcov(1, 1)
 case (ivar_alpha)
    val = alpha
 case (ivar_rhox)
    val = Gam(1)
 case (ivar_rhoy)
    val = Gam(2)
 case (ivar_rhoz)
    val = Gam(3)
 case default
    val = 0._dp
 end select

end subroutine evolve_ghg_brill_lindquist_at

!----------------------------------------------------------------
!+
!  Register Brill-Lindquist analytic outer BC for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine evolve_ghg_register_brill_lindquist_bc()
 call bc_set_analytic(bc_ghg_brill_lindquist_profile)
end subroutine evolve_ghg_register_brill_lindquist_bc

subroutine bc_ghg_brill_lindquist_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val

 call evolve_ghg_brill_lindquist_at(x, y, z, ivar, val)

end subroutine bc_ghg_brill_lindquist_profile

!----------------------------------------------------------------
!+
!  Re-express pi and rho^i from the current metric and K_ij
!+
!  Sets the harmonic auxiliary fields to their constraint-satisfying
!  values, given g_ij and K_ij. Used to prepare initial data (e.g. from
!  ADM data lacking pi/rho) so that pi and rho^i start on the constraint
!  surface; pi and rho^i are then evolved freely by their own RHS (eqns
!  8e/8f) and are not re-projected during evolution.
!+
!----------------------------------------------------------------
subroutine evolve_ghg_sync_auxiliary(mesh, u)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:)
 real(dp) :: con(8), state(ghg_nvar), dstate(3, ghg_nvar), d2gc(3, 3, 6), matter_pt(10)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, c

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call gather_fd_derivs(mesh, du, d2g)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 matter_pt = 0._dp

 ! C_perp = pi + K and C^i = -rho^i + Gamma^i are zero after pi -> pi - C_perp, rho^i -> rho^i + C^i
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          state = mesh%u(i, j, k, 1:ghg_nvar)
          dstate = transpose(du(i, j, k, :, :))
          do c = 1, 6
             d2gc(:, :, c) = d2g(i, j, k, c, :, :)
          enddo
          call ghg_constraints_point(state, dstate, d2gc, matter_pt, con)
          u(i, j, k, ivar_pi) = u(i, j, k, ivar_pi) - con(5)
          u(i, j, k, ivar_rhox:ivar_rhoz) = u(i, j, k, ivar_rhox:ivar_rhoz) + con(6:8)
       enddo
    enddo
 enddo

 mesh%u = u
 call mesh%fill_ghosts()
 u = mesh%u

end subroutine evolve_ghg_sync_auxiliary

!----------------------------------------------------------------
!+
!  L2 norm of the constraints H, M_i, C_perp and C^i, and optionally
!  the L1 norm (mean absolute value) of the Hamiltonian constraint H
!+
!----------------------------------------------------------------
subroutine evolve_ghg_constraints(mesh, t, u, cnorm, r_excise, r_outer, hnorm, mnorm)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer
 real(dp), intent(out), optional :: hnorm, mnorm
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:)
 real(dp) :: state(ghg_nvar), dstate(3, ghg_nvar), d2gc(3, 3, 6), con(8), matter_pt(10)
 real(dp) :: sumsq, sumh, summ, rexc, router, x, y, z, r
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, n, c

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call gather_fd_derivs(mesh, du, d2g)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 rexc = 0._dp
 if (present(r_excise)) rexc = r_excise
 router = huge(1._dp)
 if (present(r_outer)) router = r_outer

 sumsq = 0._dp
 sumh = 0._dp
 summ = 0._dp
 n = 0
 !$omp parallel do default(shared) collapse(2) &
 !$omp private(i, j, k, c, x, y, z, r, state, dstate, d2gc, matter_pt, con) &
 !$omp reduction(+:sumsq, sumh, summ, n)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          if (rexc > 0._dp .or. router < huge(1._dp)) then
             call mesh%coord(i, j, k, x, y, z)
             r = sqrt(x*x + y*y + z*z)
             if (r < rexc .or. r > router) cycle
          endif
          state = u(i, j, k, 1:ghg_nvar)
          call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
          dstate = transpose(du(i, j, k, :, :))
          do c = 1, 6
             d2gc(:, :, c) = d2g(i, j, k, c, :, :)
          enddo
          call ghg_constraints_point(state, dstate, d2gc, matter_pt, con)
          sumsq = sumsq + sum(con**2)
          sumh = sumh + abs(con(1))
          summ = summ + sqrt(sum(con(2:4)**2))
          n = n + 1
       enddo
    enddo
 enddo
 !$omp end parallel do

 if (n > 0) then
    cnorm = sqrt(sumsq / real(n, dp))
 else
    cnorm = 0._dp
 endif
 if (present(hnorm)) hnorm = sumh / real(max(n, 1), dp)
 if (present(mnorm)) mnorm = summ / real(max(n, 1), dp)

end subroutine evolve_ghg_constraints

!----------------------------------------------------------------
!+
!  Gather centred FD derivatives of the GHG fields on the mesh interior
!+
!----------------------------------------------------------------
subroutine gather_fd_derivs(mesh, du, d2g, d2alpha, d2beta)
 class(mesh_type), intent(in) :: mesh
 real(dp), allocatable, intent(out) :: du(:,:,:,:,:), d2g(:,:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2alpha(:,:,:,:,:), d2beta(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:), d2tmp(:,:,:,:,:)
 integer :: imin, imax, jmin, jmax, kmin, kmax, iv, c

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(du(imin:imax, jmin:jmax, kmin:kmax, 1:ghg_nvar, 1:3))
 allocate(d2g(imin:imax, jmin:jmax, kmin:kmax, 1:6, 1:3, 1:3))
 allocate(d2tmp(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))

 do iv = 1, ghg_nvar
    call fd_ddx(mesh, iv, dvar)
    du(:, :, :, iv, 1) = dvar
    call fd_ddy(mesh, iv, dvar)
    du(:, :, :, iv, 2) = dvar
    call fd_ddz(mesh, iv, dvar)
    du(:, :, :, iv, 3) = dvar
 enddo

 do c = 1, 6
    call fd_hessian(mesh, ivar_gxx + c - 1, d2tmp)
    d2g(:, :, :, c, :, :) = d2tmp
 enddo
 if (present(d2alpha)) then
    allocate(d2alpha(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
    call fd_hessian(mesh, ivar_alpha, d2alpha)
 endif
 if (present(d2beta)) then
    ! second derivatives of each shift component, d2beta(...,i,a,b)
    allocate(d2beta(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3, 1:3))
    do c = 1, 3
       call fd_hessian(mesh, ivar_betax + c - 1, d2tmp)
       d2beta(:, :, :, c, :, :) = d2tmp
    enddo
 endif

end subroutine gather_fd_derivs

!----------------------------------------------------------------
!+
!  GHG RHS on the mesh (FD derivatives + C kernel per cell)
!+
!----------------------------------------------------------------
subroutine evolve_ghg_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: dvar(:,:,:), du(:,:,:,:,:), d2g(:,:,:,:,:,:)
 real(dp), allocatable :: d2alpha(:,:,:,:,:), d2beta(:,:,:,:,:,:), dalpha_prescribed(:,:,:)
 real(dp) :: state(ghg_nvar), dstate(3, ghg_nvar), d2gc(3, 3, 6), d2bc(3, 3, 3)
 real(dp) :: matter_pt(10), prescribed_rate, rhs_pt(ghg_nvar)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv, c, lapse_code
 logical :: use_prescribed_lapse

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 dudt = 0._dp
 lapse_code = lapse_gauge_id()
 use_prescribed_lapse = (lapse_code == lapse_id_prescribed)
 call gather_fd_derivs(mesh, du, d2g, d2alpha, d2beta)
 if (use_prescribed_lapse) then
    allocate(dalpha_prescribed(1-mesh%nghost:mesh%nx+mesh%nghost, &
         1-mesh%nghost:mesh%ny+mesh%nghost, 1-mesh%nghost:mesh%nz+mesh%nghost))
    call fill_prescribed_lapse_rate(mesh, t, dalpha_prescribed)
 endif
 prescribed_rate = 0._dp
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 !$omp parallel do default(shared) collapse(2) &
 !$omp private(i, j, k, c, state, dstate, d2gc, d2bc, matter_pt, rhs_pt) firstprivate(prescribed_rate)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          state = u(i, j, k, 1:ghg_nvar)
          call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
          dstate = transpose(du(i, j, k, :, :))
          do c = 1, 6
             d2gc(:, :, c) = d2g(i, j, k, c, :, :)
          enddo
          do c = 1, 3
             d2bc(:, :, c) = d2beta(i, j, k, c, :, :)
          enddo
          if (use_prescribed_lapse) prescribed_rate = dalpha_prescribed(i, j, k)
          call ghg_rhs_point(state, dstate, d2gc, d2alpha(i, j, k, :, :), d2bc, matter_pt, kappa1, &
               lapse_code, harmonic_f, prescribed_rate, rhs_pt)
          dudt(i, j, k, 1:ghg_nvar) = rhs_pt
       enddo
    enddo
 enddo
 !$omp end parallel do

 if (eps_diss > 0._dp) then
    do iv = 1, ghg_nvar
       call dissipation_ko_rate(mesh, iv, dvar, eps=eps_diss)
       !$omp parallel do default(shared) private(i, j, k)
       do k = kmin, kmax
          do j = jmin, jmax
             do i = imin, imax
                dudt(i, j, k, iv) = dudt(i, j, k, iv) + dvar(i, j, k)
             enddo
          enddo
       enddo
       !$omp end parallel do
    enddo
 endif

 if (use_prescribed_lapse) deallocate(dalpha_prescribed)

end subroutine evolve_ghg_rhs

!----------------------------------------------------------------
!+
!  Extract ADM (alpha, beta, g_ij) from GHG state
!+
!----------------------------------------------------------------
subroutine evolve_ghg_to_adm(mesh, t, u, alpha, beta, g3)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: alpha(:,:,:)
 real(dp), intent(out) :: beta(:,:,:,:)
 real(dp), intent(out) :: g3(:,:,:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          alpha(i, j, k) = u(i, j, k, ivar_alpha)
          beta(1, i, j, k) = u(i, j, k, ivar_betax)
          beta(2, i, j, k) = u(i, j, k, ivar_betay)
          beta(3, i, j, k) = u(i, j, k, ivar_betaz)
          g3(1, 1, i, j, k) = u(i, j, k, ivar_gxx)
          g3(1, 2, i, j, k) = u(i, j, k, ivar_gxy)
          g3(1, 3, i, j, k) = u(i, j, k, ivar_gxz)
          g3(2, 1, i, j, k) = g3(1, 2, i, j, k)
          g3(2, 2, i, j, k) = u(i, j, k, ivar_gyy)
          g3(2, 3, i, j, k) = u(i, j, k, ivar_gyz)
          g3(3, 1, i, j, k) = g3(1, 3, i, j, k)
          g3(3, 2, i, j, k) = g3(2, 3, i, j, k)
          g3(3, 3, i, j, k) = u(i, j, k, ivar_gzz)
       enddo
    enddo
 enddo

end subroutine evolve_ghg_to_adm

!----------------------------------------------------------------
!+
!  Populate GHG state from ADM variables and sync harmonic auxiliaries
!+
!  Sets g_ij, alpha, beta^i and (if given) K_ij from the caller. pi and rho^i
!  are projected onto the harmonic constraint surface from the metric via
!  evolve_ghg_sync_auxiliary (required for consistent evolution on curved data).
!+
!----------------------------------------------------------------
subroutine evolve_ghg_from_adm(mesh, t, alpha, beta, g3, u, kij)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: alpha(:,:,:)
 real(dp), intent(in) :: beta(:,:,:,:)
 real(dp), intent(in) :: g3(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: kij(:,:,:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ivar_gxx) = g3(1, 1, i, j, k)
          u(i, j, k, ivar_gxy) = g3(1, 2, i, j, k)
          u(i, j, k, ivar_gxz) = g3(1, 3, i, j, k)
          u(i, j, k, ivar_gyy) = g3(2, 2, i, j, k)
          u(i, j, k, ivar_gyz) = g3(2, 3, i, j, k)
          u(i, j, k, ivar_gzz) = g3(3, 3, i, j, k)
          u(i, j, k, ivar_alpha) = alpha(i, j, k)
          u(i, j, k, ivar_betax) = beta(1, i, j, k)
          u(i, j, k, ivar_betay) = beta(2, i, j, k)
          u(i, j, k, ivar_betaz) = beta(3, i, j, k)
          if (present(kij)) then
             u(i, j, k, ivar_Kxx) = kij(1, 1, i, j, k)
             u(i, j, k, ivar_Kxy) = kij(1, 2, i, j, k)
             u(i, j, k, ivar_Kxz) = kij(1, 3, i, j, k)
             u(i, j, k, ivar_Kyy) = kij(2, 2, i, j, k)
             u(i, j, k, ivar_Kyz) = kij(2, 3, i, j, k)
             u(i, j, k, ivar_Kzz) = kij(3, 3, i, j, k)
          endif
       enddo
    enddo
 enddo

 if (.not. allocated(mesh%u)) then
    write(*,'(a)') ' ERROR: evolve_ghg_from_adm requires allocated mesh%u'
    stop 1
 endif
 call evolve_ghg_sync_auxiliary(mesh, u)

end subroutine evolve_ghg_from_adm

!----------------------------------------------------------------
!+
!  Export 4-metric grid for Phantom / GRSPH coupling
!+
!----------------------------------------------------------------
subroutine evolve_ghg_export_spacetime_grid(mesh, t, u, grid)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 type(spacetime_grid_type), intent(inout) :: grid
 real(dp) :: gcov(0:3, 0:3), gcon(0:3, 0:3), alpha, beta(3), g3(3, 3)
 integer :: i, j, k, mu, nu

 call spacetime_grid_allocate(grid, mesh%nx, mesh%ny, mesh%nz, &
      mesh%dx, mesh%dy, mesh%dz, mesh%x0, mesh%y0, mesh%z0)

 !$omp parallel do default(shared) collapse(2) &
 !$omp private(i, j, k, mu, nu, alpha, beta, g3, gcov, gcon)
 do k = 1, mesh%nz
    do j = 1, mesh%ny
       do i = 1, mesh%nx
          alpha = u(i, j, k, ivar_alpha)
          beta(1) = u(i, j, k, ivar_betax)
          beta(2) = u(i, j, k, ivar_betay)
          beta(3) = u(i, j, k, ivar_betaz)
          g3(1, 1) = u(i, j, k, ivar_gxx)
          g3(2, 2) = u(i, j, k, ivar_gyy)
          g3(3, 3) = u(i, j, k, ivar_gzz)
          g3(1, 2) = u(i, j, k, ivar_gxy)
          g3(1, 3) = u(i, j, k, ivar_gxz)
          g3(2, 3) = u(i, j, k, ivar_gyz)
          g3(2, 1) = g3(1, 2)
          g3(3, 1) = g3(1, 3)
          g3(3, 2) = g3(2, 3)

          gcov = 0._dp
          gcov(0, 0) = -alpha*alpha + beta(1)*beta(1)*g3(1, 1) &
               + beta(2)*beta(2)*g3(2, 2) + beta(3)*beta(3)*g3(3, 3) &
               + 2._dp*(beta(1)*beta(2)*g3(1, 2) + beta(1)*beta(3)*g3(1, 3) &
               + beta(2)*beta(3)*g3(2, 3))
          gcov(0, 1) = beta(1)*g3(1, 1) + beta(2)*g3(1, 2) + beta(3)*g3(1, 3)
          gcov(0, 2) = beta(1)*g3(1, 2) + beta(2)*g3(2, 2) + beta(3)*g3(2, 3)
          gcov(0, 3) = beta(1)*g3(1, 3) + beta(2)*g3(2, 3) + beta(3)*g3(3, 3)
          gcov(1, 0) = gcov(0, 1)
          gcov(2, 0) = gcov(0, 2)
          gcov(3, 0) = gcov(0, 3)
          gcov(1, 1) = g3(1, 1)
          gcov(1, 2) = g3(1, 2)
          gcov(1, 3) = g3(1, 3)
          gcov(2, 1) = g3(1, 2)
          gcov(2, 2) = g3(2, 2)
          gcov(2, 3) = g3(2, 3)
          gcov(3, 1) = g3(1, 3)
          gcov(3, 2) = g3(2, 3)
          gcov(3, 3) = g3(3, 3)

          call geom_inverse_metric(gcov, gcon)
          do nu = 0, 3
             do mu = 0, 3
                grid%gcov(mu, nu, i, j, k) = gcov(mu, nu)
                grid%gcon(mu, nu, i, j, k) = gcon(mu, nu)
             enddo
          enddo
          grid%sqrtg(i, j, k) = spacetime_grid_sqrt_det(gcov)
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine evolve_ghg_export_spacetime_grid

!----------------------------------------------------------------
!+
!  Largest volume expansion rate |alpha K| on the mesh interior,
!  with K = g^ij K_ij
!+
!----------------------------------------------------------------
real(dp) function evolve_ghg_max_expansion(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp) :: g6(6), gi(6), trk, rate
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 rate = 0._dp
 !$omp parallel do default(shared) collapse(2) private(i, j, k, g6, gi, trk) reduction(max:rate)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          g6 = u(i, j, k, ivar_gxx:ivar_gzz)
          call invert_sym3(g6, gi)
          ! g^ij K_ij with off-diagonal components counted twice
          trk = gi(1)*u(i, j, k, ivar_Kxx) + gi(4)*u(i, j, k, ivar_Kyy) + gi(6)*u(i, j, k, ivar_Kzz) &
               + 2._dp*(gi(2)*u(i, j, k, ivar_Kxy) + gi(3)*u(i, j, k, ivar_Kxz) + gi(5)*u(i, j, k, ivar_Kyz))
          rate = max(rate, abs(u(i, j, k, ivar_alpha) * trk))
       enddo
    enddo
 enddo
 !$omp end parallel do
 evolve_ghg_max_expansion = rate

end function evolve_ghg_max_expansion

end module evolve_ghg
