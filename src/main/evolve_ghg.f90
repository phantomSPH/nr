!--------------------------------------------------------------------------!
! NR code — vacuum GHG evolution
!--------------------------------------------------------------------------!
module evolve_ghg
!
! Vacuum 3+1 generalized harmonic gauge evolution (Brown 2011).
! Spatial derivatives use fd_operators at options%fd_order.
!
! :References: Brown, Phys. Rev. D 84, 024034 (2011)
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, kappa1
!
! :Dependencies: kinds, mesh_base, fd_operators, dissipation, ghg_layout, ghg_c,
!                 geom_c, spacetime_grid, options, metric_analytic, boundary_conditions
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_d2dx2, fd_d2dy2, fd_d2dz2, &
      fd_d2dxdy, fd_d2dxdz, fd_d2dydz
 use dissipation, only: dissipation_ko_rate
 use ghg_layout
 use ghg_c, only: ghg_rhs_point, ghg_constraints_point
 use metric_analytic, only: metric_schwarzschild_gcov
 use geom_c, only: geom_inverse_metric
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_allocate, spacetime_grid_sqrt_det
 use options, only: fd_order, eps_diss, kappa1
 use boundary_conditions, only: bc_set_analytic
 implicit none

 public :: evolve_ghg_nvars
 public :: evolve_ghg_init_minkowski
 public :: evolve_ghg_init_gauge_wave
 public :: evolve_ghg_init_schwarzschild
 public :: evolve_ghg_schwarzschild_at
 public :: evolve_ghg_register_schwarzschild_bc
 public :: evolve_ghg_sync_auxiliary
 public :: evolve_ghg_rhs
 public :: evolve_ghg_constraints
 public :: evolve_ghg_to_adm
 public :: evolve_ghg_from_adm
 public :: evolve_ghg_export_spacetime_grid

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
 real(dp) :: x, y, z, phase, h, Kxx, g6(6), dg6(6, 3), gamma(3, 3, 3)
 real(dp) :: Gup(3)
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

          g6 = 0._dp
          g6(1) = u(i, j, k, ivar_gxx)
          g6(4) = u(i, j, k, ivar_gyy)
          g6(6) = u(i, j, k, ivar_gzz)
          dg6 = 0._dp
          dg6(1, 1) = amplitude * kx * cos(phase)
          call ghg_christoffel_flat(g6, dg6, gamma)
          call ghg_gamma_contract(g6, gamma, Gup)
          u(i, j, k, ivar_pi) = -Kxx / g6(1)
          u(i, j, k, ivar_rhox) = Gup(1)
          u(i, j, k, ivar_rhoy) = Gup(2)
          u(i, j, k, ivar_rhoz) = Gup(3)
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
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2alpha(:,:,:,:,:)
 real(dp) :: state(ghg_nvar)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call ghg_gather_fd_derivs(mesh, du, d2g, d2alpha)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call ghg_pack_state(mesh%u, mesh%nghost, i, j, k, state)
          call ghg_sync_point(state, du(i, j, k, :, :))
          call ghg_unpack_state(state, mesh%nghost, u, i, j, k)
       enddo
    enddo
 enddo

 mesh%u = u
 call mesh%fill_ghosts()
 u = mesh%u

end subroutine evolve_ghg_sync_auxiliary

!----------------------------------------------------------------
!+
!  Set pi and rho^i in state from metric, K, and gathered dg
!+
!----------------------------------------------------------------
subroutine ghg_sync_point(state, du_pt)
 real(dp), intent(inout) :: state(ghg_nvar)
 real(dp), intent(in) :: du_pt(ghg_nvar, 3)
 real(dp) :: g6(6), K6(6), dg6(6, 3), gi(6), gamma(3, 3, 3), Gup(3), Ktrace
 integer :: c

 g6(1) = state(ivar_gxx)
 g6(2) = state(ivar_gxy)
 g6(3) = state(ivar_gxz)
 g6(4) = state(ivar_gyy)
 g6(5) = state(ivar_gyz)
 g6(6) = state(ivar_gzz)
 K6(1) = state(ivar_Kxx)
 K6(2) = state(ivar_Kxy)
 K6(3) = state(ivar_Kxz)
 K6(4) = state(ivar_Kyy)
 K6(5) = state(ivar_Kyz)
 K6(6) = state(ivar_Kzz)
 do c = 1, 6
    dg6(c, 1) = du_pt(ivar_gxx + c - 1, 1)
    dg6(c, 2) = du_pt(ivar_gxx + c - 1, 2)
    dg6(c, 3) = du_pt(ivar_gxx + c - 1, 3)
 enddo
 call ghg_invert3(g6, gi)
 Ktrace = gi(1)*K6(1) + gi(4)*K6(4) + gi(6)*K6(6) &
      + 2._dp*(gi(2)*K6(2) + gi(3)*K6(3) + gi(5)*K6(5))
 state(ivar_pi) = -Ktrace
 call ghg_christoffel_flat(g6, dg6, gamma)
 call ghg_gamma_contract(g6, gamma, Gup)
 state(ivar_rhox) = Gup(1)
 state(ivar_rhoy) = Gup(2)
 state(ivar_rhoz) = Gup(3)

end subroutine ghg_sync_point

!----------------------------------------------------------------
!+
!  Christoffel symbols for spatial metric (flat-background GHG)
!+
!----------------------------------------------------------------
subroutine ghg_christoffel_flat(g, dg, gamma)
 real(dp), intent(in) :: g(6), dg(6, 3)
 real(dp), intent(out) :: gamma(3, 3, 3)
 real(dp) :: gi(6)
 integer :: i, j, k, l

 call ghg_invert3(g, gi)
 gamma = 0._dp
 do k = 1, 3
    do i = 1, 3
       do j = 1, 3
          do l = 1, 3
             gamma(k, i, j) = gamma(k, i, j) &
                  + 0.5_dp * gi(ghg_gcomp(k, l)) &
                  * (dg(ghg_gcomp(j, l), i) + dg(ghg_gcomp(i, l), j) - dg(ghg_gcomp(i, j), l))
          enddo
       enddo
    enddo
 enddo

end subroutine ghg_christoffel_flat

!----------------------------------------------------------------
!+
!  Contract Christoffels with inverse metric: Gamma^i = g^jk Gamma^i_jk
!+
!----------------------------------------------------------------
subroutine ghg_gamma_contract(g, gamma, Gup)
 real(dp), intent(in) :: g(6), gamma(3, 3, 3)
 real(dp), intent(out) :: Gup(3)
 real(dp) :: gi(6)
 integer :: i, j, k

 call ghg_invert3(g, gi)
 Gup = 0._dp
 do i = 1, 3
    do j = 1, 3
       do k = 1, 3
          Gup(i) = Gup(i) + gi(ghg_gcomp(j, k)) * gamma(i, j, k)
       enddo
    enddo
 enddo

end subroutine ghg_gamma_contract

!----------------------------------------------------------------
!+
!  Symmetric metric component index (0-based i,j -> 0..5)
!+
!----------------------------------------------------------------
integer function ghg_gcomp(i, j)
 integer, intent(in) :: i, j
 integer :: a, b

 a = i
 b = j
 if (b < a) then
    b = i
    a = j
 endif
 if (a == 1 .and. b == 1) then
    ghg_gcomp = 1
 else if (a == 2 .and. b == 2) then
    ghg_gcomp = 4
 else if (a == 3 .and. b == 3) then
    ghg_gcomp = 6
 else if (a == 1 .and. b == 2) then
    ghg_gcomp = 2
 else if (a == 1 .and. b == 3) then
    ghg_gcomp = 3
 else
    ghg_gcomp = 5
 endif
end function ghg_gcomp

!----------------------------------------------------------------
!+
!  Invert 3x3 symmetric metric stored in length-6 packed form
!+
!----------------------------------------------------------------
subroutine ghg_invert3(g, gi)
 real(dp), intent(in) :: g(6)
 real(dp), intent(out) :: gi(6)
 real(dp) :: detg

 detg = g(1)*(g(4)*g(6) - g(5)*g(5)) - g(2)*(g(2)*g(6) - g(5)*g(3)) &
      + g(3)*(g(2)*g(5) - g(4)*g(3))
 if (abs(detg) < 1.d-30) detg = 1.d-30
 gi(1) = (g(4)*g(6) - g(5)*g(5)) / detg
 gi(2) = (g(3)*g(5) - g(2)*g(6)) / detg
 gi(3) = (g(2)*g(5) - g(3)*g(4)) / detg
 gi(4) = (g(1)*g(6) - g(3)*g(3)) / detg
 gi(5) = (g(2)*g(3) - g(1)*g(5)) / detg
 gi(6) = (g(1)*g(4) - g(2)*g(2)) / detg

end subroutine ghg_invert3

!----------------------------------------------------------------
!+
!  Hamiltonian, momentum, and harmonic constraint L2 norm
!+
!----------------------------------------------------------------
subroutine evolve_ghg_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2alpha(:,:,:,:,:)
 real(dp) :: state(ghg_nvar), dstate(ghg_nvar, 3), d2gc(6, 3, 3), d2ac(3, 3)
 real(dp) :: Cperp, Cvec(3), H, Mi(3), sumsq, rexc, router, x, y, z, r
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv, n

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call ghg_gather_fd_derivs(mesh, du, d2g, d2alpha)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 rexc = 0._dp
 if (present(r_excise)) rexc = r_excise
 router = huge(1._dp)
 if (present(r_outer)) router = r_outer

 sumsq = 0._dp
 n = 0
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          if (rexc > 0._dp .or. router < huge(1._dp)) then
             call mesh%coord(i, j, k, x, y, z)
             r = sqrt(x*x + y*y + z*z)
             if (r < rexc .or. r > router) cycle
          endif
          call ghg_pack_state(u, mesh%nghost, i, j, k, state)
          do iv = 1, ghg_nvar
             dstate(iv, 1) = du(i, j, k, iv, 1)
             dstate(iv, 2) = du(i, j, k, iv, 2)
             dstate(iv, 3) = du(i, j, k, iv, 3)
          enddo
          d2gc = d2g(i, j, k, :, :, :)
          d2ac = d2alpha(i, j, k, :, :)
          call ghg_constraints_point(state, dstate, d2gc, d2ac, Cperp, Cvec, H, Mi)
          sumsq = sumsq + Cperp*Cperp + Cvec(1)*Cvec(1) + Cvec(2)*Cvec(2) &
               + Cvec(3)*Cvec(3) + H*H + Mi(1)*Mi(1) + Mi(2)*Mi(2) + Mi(3)*Mi(3)
          n = n + 1
       enddo
    enddo
 enddo

 if (n > 0) then
    cnorm = sqrt(sumsq / real(n, dp))
 else
    cnorm = 0._dp
 endif

end subroutine evolve_ghg_constraints

!----------------------------------------------------------------
!+
!  Gather centred FD derivatives of GHG fields on the mesh interior
!+
!----------------------------------------------------------------
subroutine ghg_gather_fd_derivs(mesh, du, d2g, d2alpha, d2beta)
 class(mesh_type), intent(in) :: mesh
 real(dp), allocatable, intent(out) :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2alpha(:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2beta(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:)
 integer :: imin, imax, jmin, jmax, kmin, kmax, iv, c, d

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(du(imin:imax, jmin:jmax, kmin:kmax, 1:ghg_nvar, 1:3))
 allocate(d2g(imin:imax, jmin:jmax, kmin:kmax, 1:6, 1:3, 1:3))
 allocate(d2alpha(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
 if (present(d2beta)) then
    allocate(d2beta(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3, 1:3))
    d2beta = 0._dp
 endif
 d2g = 0._dp
 d2alpha = 0._dp

 do iv = 1, ghg_nvar
    call fd_ddx(mesh, iv, dvar)
    du(:, :, :, iv, 1) = dvar
    call fd_ddy(mesh, iv, dvar)
    du(:, :, :, iv, 2) = dvar
    call fd_ddz(mesh, iv, dvar)
    du(:, :, :, iv, 3) = dvar
 enddo

 do c = 1, 6
    iv = ivar_gxx + c - 1
    call gather_hessian(mesh, iv, d2g, c)
 enddo
 call gather_hessian_alpha(mesh, ivar_alpha, d2alpha)
 if (present(d2beta)) then
    do d = 1, 3
       iv = ivar_betax + d - 1
       call gather_hessian_beta(mesh, iv, d2beta, d)
    enddo
 endif

end subroutine ghg_gather_fd_derivs

!----------------------------------------------------------------
!+
!  Gather the full FD Hessian of g_ij component c into d2g(:,:,:,c,:,:)
!+
!----------------------------------------------------------------
subroutine gather_hessian(mesh, iv, d2f, c)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: iv, c
 real(dp), allocatable, intent(inout) :: d2f(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:)

 call fd_d2dx2(mesh, iv, dvar)
 d2f(:, :, :, c, 1, 1) = dvar
 call fd_d2dy2(mesh, iv, dvar)
 d2f(:, :, :, c, 2, 2) = dvar
 call fd_d2dz2(mesh, iv, dvar)
 d2f(:, :, :, c, 3, 3) = dvar
 call fd_d2dxdy(mesh, iv, dvar)
 d2f(:, :, :, c, 1, 2) = dvar
 d2f(:, :, :, c, 2, 1) = dvar
 call fd_d2dxdz(mesh, iv, dvar)
 d2f(:, :, :, c, 1, 3) = dvar
 d2f(:, :, :, c, 3, 1) = dvar
 call fd_d2dydz(mesh, iv, dvar)
 d2f(:, :, :, c, 2, 3) = dvar
 d2f(:, :, :, c, 3, 2) = dvar

end subroutine gather_hessian

!----------------------------------------------------------------
!+
!  Gather the full FD Hessian of alpha into d2alpha(:,:,:,:,:)
!+
!----------------------------------------------------------------
subroutine gather_hessian_alpha(mesh, iv, d2f)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: iv
 real(dp), allocatable, intent(inout) :: d2f(:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:)

 call fd_d2dx2(mesh, iv, dvar)
 d2f(:, :, :, 1, 1) = dvar
 call fd_d2dy2(mesh, iv, dvar)
 d2f(:, :, :, 2, 2) = dvar
 call fd_d2dz2(mesh, iv, dvar)
 d2f(:, :, :, 3, 3) = dvar
 call fd_d2dxdy(mesh, iv, dvar)
 d2f(:, :, :, 1, 2) = dvar
 d2f(:, :, :, 2, 1) = dvar
 call fd_d2dxdz(mesh, iv, dvar)
 d2f(:, :, :, 1, 3) = dvar
 d2f(:, :, :, 3, 1) = dvar
 call fd_d2dydz(mesh, iv, dvar)
 d2f(:, :, :, 2, 3) = dvar
 d2f(:, :, :, 3, 2) = dvar

end subroutine gather_hessian_alpha

!----------------------------------------------------------------
!+
!  Gather the full FD Hessian of beta_d into d2beta(:,:,:,d,:,:)
!+
!----------------------------------------------------------------
subroutine gather_hessian_beta(mesh, iv, d2f, d)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: iv, d
 real(dp), allocatable, intent(inout) :: d2f(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:)

 call fd_d2dx2(mesh, iv, dvar)
 d2f(:, :, :, d, 1, 1) = dvar
 call fd_d2dy2(mesh, iv, dvar)
 d2f(:, :, :, d, 2, 2) = dvar
 call fd_d2dz2(mesh, iv, dvar)
 d2f(:, :, :, d, 3, 3) = dvar
 call fd_d2dxdy(mesh, iv, dvar)
 d2f(:, :, :, d, 1, 2) = dvar
 d2f(:, :, :, d, 2, 1) = dvar
 call fd_d2dxdz(mesh, iv, dvar)
 d2f(:, :, :, d, 1, 3) = dvar
 d2f(:, :, :, d, 3, 1) = dvar
 call fd_d2dydz(mesh, iv, dvar)
 d2f(:, :, :, d, 2, 3) = dvar
 d2f(:, :, :, d, 3, 2) = dvar

end subroutine gather_hessian_beta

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
 real(dp), allocatable :: d2alpha(:,:,:,:,:), d2beta(:,:,:,:,:,:)
 real(dp) :: state(ghg_nvar), dstate(ghg_nvar, 3), d2gc(6, 3, 3), d2ac(3, 3)
 real(dp) :: d2bc(3, 3, 3), rhs_pt(ghg_nvar)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 dudt = 0._dp
 call ghg_gather_fd_derivs(mesh, du, d2g, d2alpha, d2beta)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          do iv = 1, ghg_nvar
             dstate(iv, 1) = du(i, j, k, iv, 1)
             dstate(iv, 2) = du(i, j, k, iv, 2)
             dstate(iv, 3) = du(i, j, k, iv, 3)
          enddo
          d2gc = d2g(i, j, k, :, :, :)
          d2ac = d2alpha(i, j, k, :, :)
          d2bc = d2beta(i, j, k, :, :, :)
          call ghg_pack_state(mesh%u, mesh%nghost, i, j, k, state)
          call ghg_rhs_point(state, dstate, d2gc, d2ac, d2bc, kappa1, rhs_pt)
          call ghg_unpack_state(rhs_pt, mesh%nghost, dudt, i, j, k)
       enddo
    enddo
 enddo

 if (eps_diss > 0._dp) then
    do iv = 1, ghg_nvar
       call dissipation_ko_rate(mesh, iv, dvar, eps=eps_diss)
       do k = kmin, kmax
          do j = jmin, jmax
             do i = imin, imax
                dudt(i, j, k, iv) = dudt(i, j, k, iv) + dvar(i, j, k)
             enddo
          enddo
       enddo
    enddo
 endif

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
!  Sets g_ij, alpha, beta^i from the caller; K_ij remain zero. pi and rho^i
!  are projected onto the harmonic constraint surface from the metric via
!  evolve_ghg_sync_auxiliary (required for consistent evolution on curved data).
!+
!----------------------------------------------------------------
subroutine evolve_ghg_from_adm(mesh, t, alpha, beta, g3, u)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: alpha(:,:,:)
 real(dp), intent(in) :: beta(:,:,:,:)
 real(dp), intent(in) :: g3(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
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

end subroutine evolve_ghg_export_spacetime_grid

end module evolve_ghg
