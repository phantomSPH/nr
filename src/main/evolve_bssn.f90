!--------------------------------------------------------------------------!
! NR code — vacuum chi-BSSN evolution
!--------------------------------------------------------------------------!
module evolve_bssn
!
! Vacuum BSSN evolution with 1+log lapse and Gamma-driver shift.
! Spatial derivatives use fd_operators at nr_options%fd_order.
!
! :References: Shibata, Numerical Relativity
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, bssn_eta, lapse_gauge
!
! :Dependencies: kinds, mesh_base, fd_operators, dissipation, bssn_layout, bssn_c,
!                 metric_analytic, geom_c, spacetime_grid, options, gauge_prescribed
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_d2dx2, fd_d2dy2, fd_d2dz2, &
      fd_d2dxdy, fd_d2dxdz, fd_d2dydz
 use dissipation, only: dissipation_ko_rate
 use bssn_layout
 use matter_source, only: point_matter
 use matrix_utils, only: invert_sym3
 use bssn_c, only: bssn_rhs_point, bssn_constraints_point
 use metric_analytic, only: metric_schwarzschild_gcov
 use geom_c, only: geom_inverse_metric
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_allocate, spacetime_grid_sqrt_det
 use nr_options, only: fd_order, eps_diss, bssn_eta, lapse_gauge_id, lapse_id_prescribed, harmonic_f
 use gauge_prescribed, only: fill_prescribed_lapse_rate
 use boundary_conditions, only: bc_set_analytic
 implicit none

 public :: evolve_bssn_nvars
 public :: evolve_bssn_init_minkowski
 public :: evolve_bssn_init_schwarzschild
 public :: evolve_bssn_schwarzschild_at
 public :: evolve_bssn_register_schwarzschild_bc
 public :: evolve_bssn_rhs
 public :: evolve_bssn_constraints
 public :: evolve_bssn_to_adm
 public :: evolve_bssn_from_adm
 public :: evolve_bssn_export_spacetime_grid
 public :: bssn_conformal_connection

 private

contains

!----------------------------------------------------------------
!+
!  Number of BSSN evolved variables
!+
!----------------------------------------------------------------
integer function evolve_bssn_nvars()
 evolve_bssn_nvars = bssn_nvar
end function evolve_bssn_nvars

!----------------------------------------------------------------
!+
!  Flat Minkowski BSSN data on the mesh interior
!+
!----------------------------------------------------------------
subroutine evolve_bssn_init_minkowski(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ivar_chi) = 1._dp
          u(i, j, k, ivar_gxx) = 1._dp
          u(i, j, k, ivar_gyy) = 1._dp
          u(i, j, k, ivar_gzz) = 1._dp
          u(i, j, k, ivar_alpha) = 1._dp
       enddo
    enddo
 enddo

end subroutine evolve_bssn_init_minkowski

!----------------------------------------------------------------
!+
!  Stationary isotropic Schwarzschild BSSN data (M=2)
!+
!----------------------------------------------------------------
subroutine evolve_bssn_init_schwarzschild(mesh, u)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp) :: x, y, z, r, psi, alpha, chi
 real(dp) :: gcov(0:3, 0:3)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 u = 0._dp

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          r = sqrt(x*x + y*y + z*z)
          if (r < 1.d-12) r = 1.d-12

          call metric_schwarzschild_gcov(x, y, z, gcov)
          psi = gcov(1, 1)**0.25_dp
          alpha = sqrt(max(-gcov(0, 0), 0._dp))
          chi = psi**(-4._dp)

          u(i, j, k, ivar_chi) = chi
          u(i, j, k, ivar_gxx) = 1._dp
          u(i, j, k, ivar_gyy) = 1._dp
          u(i, j, k, ivar_gzz) = 1._dp
          u(i, j, k, ivar_alpha) = alpha
          u(i, j, k, ivar_K) = 0._dp

          ! conformally flat gtilde_ij = delta_ij, so Gammatilde^i = 0
          u(i, j, k, ivar_Gamx) = 0._dp
          u(i, j, k, ivar_Gamy) = 0._dp
          u(i, j, k, ivar_Gamz) = 0._dp
       enddo
    enddo
 enddo

end subroutine evolve_bssn_init_schwarzschild

!----------------------------------------------------------------
!+
!  Single BSSN variable of stationary isotropic Schwarzschild (M=2)
!  at a Cartesian point (for analytic outer boundary fill)
!+
!----------------------------------------------------------------
subroutine evolve_bssn_schwarzschild_at(x, y, z, ivar, val)
 real(dp), intent(in) :: x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: r, psi, alpha, chi
 real(dp) :: gcov(0:3, 0:3)

 r = sqrt(x*x + y*y + z*z)
 if (r < 1.d-12) r = 1.d-12

 call metric_schwarzschild_gcov(x, y, z, gcov)
 psi = gcov(1, 1)**0.25_dp
 alpha = sqrt(max(-gcov(0, 0), 0._dp))
 chi = psi**(-4._dp)

 select case (ivar)
 case (ivar_chi)
    val = chi
 case (ivar_gxx, ivar_gyy, ivar_gzz)
    val = 1._dp
 case (ivar_alpha)
    val = alpha
 case (ivar_K)
    val = 0._dp
 case (ivar_Gamx)
    val = 0._dp
 case (ivar_Gamy)
    val = 0._dp
 case (ivar_Gamz)
    val = 0._dp
 case default
    val = 0._dp
 end select

end subroutine evolve_bssn_schwarzschild_at

!----------------------------------------------------------------
!+
!  Register Schwarzschild analytic outer BC for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine evolve_bssn_register_schwarzschild_bc()
 call bc_set_analytic(bc_bssn_schwarzschild_profile)
end subroutine evolve_bssn_register_schwarzschild_bc

!----------------------------------------------------------------
!+
!  Analytic boundary profile callback for boundary_conditions
!+
!----------------------------------------------------------------
subroutine bc_bssn_schwarzschild_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val

 call evolve_bssn_schwarzschild_at(x, y, z, ivar, val)

end subroutine bc_bssn_schwarzschild_profile

!----------------------------------------------------------------
!+
!  Hamiltonian and momentum constraint norm (L2 on interior).
!
!  r_excise optionally excludes grid points within a coordinate radius of
!  the origin from the norm, as is standard practice around a BSSN puncture
!  (a true coordinate singularity of the conformal factor): no finite grid
!  resolution can resolve the diverging 1/r puncture profile itself, so
!  constraint violation immediately next to it is dominated by that
!  unresolved feature rather than by any error in the evolution equations.
!
!  r_outer optionally excludes points beyond a coordinate radius: an
!  isolated (asymptotically flat) puncture is not actually periodic, so on
!  a periodic mesh the 1/r profile has a discontinuous derivative where it
!  wraps around at the domain edge, contaminating points close to it in the
!  same way as the puncture itself. Real codes avoid this with radiative
!  (non-periodic) outer boundaries; here we simply exclude that layer.
!+
!----------------------------------------------------------------
subroutine evolve_bssn_constraints(mesh, t, u, cnorm, r_excise, r_outer)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2chi(:,:,:,:,:)
 real(dp) :: state(bssn_nvar), dstate(bssn_nvar, 3), d2gc(6, 3, 3), d2chic(3, 3)
 real(dp) :: H, Mi(3), sumsq, rexc, router, x, y, z, r, matter_pt(10)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv, n

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call bssn_gather_fd_derivs(mesh, du, d2g, d2chi)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 rexc = 0._dp
 if (present(r_excise)) rexc = r_excise
 router = huge(1._dp)
 if (present(r_outer)) router = r_outer

 ! true L2 (root-mean-square) norm over all interior points, as documented above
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
          call bssn_pack_state(u, mesh%nghost, i, j, k, state)
          call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
          do iv = 1, bssn_nvar
             dstate(iv, 1) = du(i, j, k, iv, 1)
             dstate(iv, 2) = du(i, j, k, iv, 2)
             dstate(iv, 3) = du(i, j, k, iv, 3)
          enddo
          d2gc = d2g(i, j, k, :, :, :)
          d2chic = d2chi(i, j, k, :, :)
          call bssn_constraints_point(state, dstate, d2gc, d2chic, matter_pt, H, Mi)
          sumsq = sumsq + H*H + Mi(1)*Mi(1) + Mi(2)*Mi(2) + Mi(3)*Mi(3)
          n = n + 1
       enddo
    enddo
 enddo

 if (n > 0) then
    cnorm = sqrt(sumsq / real(n, dp))
 else
    cnorm = 0._dp
 endif

end subroutine evolve_bssn_constraints

!----------------------------------------------------------------
!+
!  Gather centred FD derivatives of BSSN fields on the mesh interior
!+
!----------------------------------------------------------------
subroutine bssn_gather_fd_derivs(mesh, du, d2g, d2chi, d2alpha, d2beta)
 class(mesh_type), intent(in) :: mesh
 real(dp), allocatable, intent(out) :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2chi(:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2alpha(:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2beta(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:), d2tmp(:,:,:,:,:)
 integer :: imin, imax, jmin, jmax, kmin, kmax, iv, c

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(du(imin:imax, jmin:jmax, kmin:kmax, 1:bssn_nvar, 1:3))
 allocate(d2g(imin:imax, jmin:jmax, kmin:kmax, 1:6, 1:3, 1:3))
 allocate(d2chi(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
 d2g = 0._dp
 d2chi = 0._dp

 do iv = 1, bssn_nvar
    call fd_ddx(mesh, iv, dvar)
    du(:, :, :, iv, 1) = dvar
    call fd_ddy(mesh, iv, dvar)
    du(:, :, :, iv, 2) = dvar
    call fd_ddz(mesh, iv, dvar)
    du(:, :, :, iv, 3) = dvar
 enddo

 call gather_hessian(mesh, ivar_chi, d2chi)

 do c = 1, 6
    iv = ivar_gxx + c - 1
    call fd_d2dx2(mesh, iv, dvar)
    d2g(:, :, :, c, 1, 1) = dvar
    call fd_d2dy2(mesh, iv, dvar)
    d2g(:, :, :, c, 2, 2) = dvar
    call fd_d2dz2(mesh, iv, dvar)
    d2g(:, :, :, c, 3, 3) = dvar
    call fd_d2dxdy(mesh, iv, dvar)
    d2g(:, :, :, c, 1, 2) = dvar
    d2g(:, :, :, c, 2, 1) = dvar
    call fd_d2dxdz(mesh, iv, dvar)
    d2g(:, :, :, c, 1, 3) = dvar
    d2g(:, :, :, c, 3, 1) = dvar
    call fd_d2dydz(mesh, iv, dvar)
    d2g(:, :, :, c, 2, 3) = dvar
    d2g(:, :, :, c, 3, 2) = dvar
 enddo

 if (present(d2alpha)) then
    allocate(d2alpha(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
    call gather_hessian(mesh, ivar_alpha, d2alpha)
 endif
 if (present(d2beta)) then
    ! second derivatives of each shift component, d2beta(...,i,a,b)
    allocate(d2beta(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3, 1:3))
    allocate(d2tmp(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
    do c = 1, 3
       call gather_hessian(mesh, ivar_betax + c - 1, d2tmp)
       d2beta(:, :, :, c, :, :) = d2tmp
    enddo
 endif

end subroutine bssn_gather_fd_derivs

!----------------------------------------------------------------
!+
!  Gather the full (symmetric) FD Hessian of a single mesh variable
!+
!----------------------------------------------------------------
subroutine gather_hessian(mesh, iv, d2f)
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

end subroutine gather_hessian

!----------------------------------------------------------------
!+
!  BSSN RHS on the mesh (FD derivatives + C kernel per cell)
!+
!----------------------------------------------------------------
subroutine evolve_bssn_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: dvar(:,:,:), du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2chi(:,:,:,:,:)
 real(dp), allocatable :: d2alpha(:,:,:,:,:), dalpha_prescribed(:,:,:), d2beta(:,:,:,:,:,:)
 real(dp) :: d2bc(3, 3, 3), matter_pt(10)
 real(dp) :: state(bssn_nvar), dstate(bssn_nvar, 3), d2gc(6, 3, 3), d2chic(3, 3), d2ac(3, 3)
 real(dp) :: rhs_pt(bssn_nvar), prescribed_rate
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, iv, lapse_code
 logical :: use_prescribed_lapse

 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 dudt = 0._dp
 lapse_code = lapse_gauge_id()
 use_prescribed_lapse = (lapse_code == lapse_id_prescribed)
 call bssn_gather_fd_derivs(mesh, du, d2g, d2chi, d2alpha, d2beta)
 if (use_prescribed_lapse) then
    allocate(dalpha_prescribed(1-mesh%nghost:mesh%nx+mesh%nghost, &
         1-mesh%nghost:mesh%ny+mesh%nghost, 1-mesh%nghost:mesh%nz+mesh%nghost))
    call fill_prescribed_lapse_rate(mesh, t, dalpha_prescribed)
 endif
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call bssn_pack_state(u, mesh%nghost, i, j, k, state)
          call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
          do iv = 1, bssn_nvar
             dstate(iv, 1) = du(i, j, k, iv, 1)
             dstate(iv, 2) = du(i, j, k, iv, 2)
             dstate(iv, 3) = du(i, j, k, iv, 3)
          enddo
          d2gc = d2g(i, j, k, :, :, :)
          d2chic = d2chi(i, j, k, :, :)
          d2ac = d2alpha(i, j, k, :, :)
          d2bc = d2beta(i, j, k, :, :, :)
          if (use_prescribed_lapse) then
             prescribed_rate = dalpha_prescribed(i, j, k)
          else
             prescribed_rate = 0._dp
          endif
          call bssn_rhs_point(state, dstate, d2gc, d2chic, d2ac, d2bc, matter_pt, bssn_eta, lapse_code, harmonic_f, &
               prescribed_rate, rhs_pt)
          call bssn_unpack_state(rhs_pt, mesh%nghost, dudt, i, j, k)
       enddo
    enddo
 enddo

 if (eps_diss > 0._dp) then
    do iv = 1, bssn_nvar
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

 if (use_prescribed_lapse) deallocate(dalpha_prescribed)

end subroutine evolve_bssn_rhs

!----------------------------------------------------------------
!+
!  Extract ADM (alpha, beta, g_ij) from BSSN state
!+
!----------------------------------------------------------------
subroutine evolve_bssn_to_adm(mesh, t, u, alpha, beta, g3)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: alpha(:,:,:)
 real(dp), intent(out) :: beta(:,:,:,:)
 real(dp), intent(out) :: g3(:,:,:,:,:)
 real(dp) :: chi
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          chi = u(i, j, k, ivar_chi)
          alpha(i, j, k) = u(i, j, k, ivar_alpha)
          beta(1, i, j, k) = u(i, j, k, ivar_betax)
          beta(2, i, j, k) = u(i, j, k, ivar_betay)
          beta(3, i, j, k) = u(i, j, k, ivar_betaz)
          g3(1, 1, i, j, k) = u(i, j, k, ivar_gxx) / chi
          g3(1, 2, i, j, k) = u(i, j, k, ivar_gxy) / chi
          g3(1, 3, i, j, k) = u(i, j, k, ivar_gxz) / chi
          g3(2, 1, i, j, k) = g3(1, 2, i, j, k)
          g3(2, 2, i, j, k) = u(i, j, k, ivar_gyy) / chi
          g3(2, 3, i, j, k) = u(i, j, k, ivar_gyz) / chi
          g3(3, 1, i, j, k) = g3(1, 3, i, j, k)
          g3(3, 2, i, j, k) = g3(2, 3, i, j, k)
          g3(3, 3, i, j, k) = u(i, j, k, ivar_gzz) / chi
       enddo
    enddo
 enddo

end subroutine evolve_bssn_to_adm

!----------------------------------------------------------------
!+
!  Populate BSSN state from ADM variables
!+
!----------------------------------------------------------------
subroutine evolve_bssn_from_adm(mesh, t, alpha, beta, g3, u, kij)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: alpha(:,:,:)
 real(dp), intent(in) :: beta(:,:,:,:)
 real(dp), intent(in) :: g3(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in), optional :: kij(:,:,:,:,:)
 real(dp) :: detg, chi, gup(3, 3), ktrace
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, a, b, c

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          detg = g3(1, 1, i, j, k)*(g3(2, 2, i, j, k)*g3(3, 3, i, j, k) - g3(2, 3, i, j, k)**2) &
               - g3(1, 2, i, j, k)*(g3(1, 2, i, j, k)*g3(3, 3, i, j, k) - g3(2, 3, i, j, k)*g3(1, 3, i, j, k)) &
               + g3(1, 3, i, j, k)*(g3(1, 2, i, j, k)*g3(2, 3, i, j, k) - g3(2, 2, i, j, k)*g3(1, 3, i, j, k))
          if (abs(detg) < 1.d-30) detg = 1.d-30
          chi = detg**(-1._dp/3._dp)
          u(i, j, k, ivar_chi) = chi
          u(i, j, k, ivar_gxx) = chi * g3(1, 1, i, j, k)
          u(i, j, k, ivar_gxy) = chi * g3(1, 2, i, j, k)
          u(i, j, k, ivar_gxz) = chi * g3(1, 3, i, j, k)
          u(i, j, k, ivar_gyy) = chi * g3(2, 2, i, j, k)
          u(i, j, k, ivar_gyz) = chi * g3(2, 3, i, j, k)
          u(i, j, k, ivar_gzz) = chi * g3(3, 3, i, j, k)
          u(i, j, k, ivar_alpha) = alpha(i, j, k)
          u(i, j, k, ivar_betax) = beta(1, i, j, k)
          u(i, j, k, ivar_betay) = beta(2, i, j, k)
          u(i, j, k, ivar_betaz) = beta(3, i, j, k)
          if (present(kij)) then
             ! K = gamma^ij K_ij and Atilde_ij = chi (K_ij - gamma_ij K / 3)
             call invert_sym3(g3(:, :, i, j, k), gup)
             ktrace = sum(gup * kij(:, :, i, j, k))
             u(i, j, k, ivar_K) = ktrace
             c = 0
             do a = 1, 3
                do b = a, 3
                   u(i, j, k, ivar_Axx + c) = chi * (kij(a, b, i, j, k) - g3(a, b, i, j, k) * ktrace / 3._dp)
                   c = c + 1
                enddo
             enddo
          endif
       enddo
    enddo
 enddo

end subroutine evolve_bssn_from_adm

!----------------------------------------------------------------
!+
!  Set the conformal connection functions from the conformal metric,
!  Gammatilde^i = gt^jk Gt^i_jk = gt^il gt^jk (d_j gt_lk - d_l gt_jk / 2),
!  using finite differences (ghost cells are filled first). The first 21
!  variables have the same layout for BSSN, Z4c and CCZ4
!+
!----------------------------------------------------------------
subroutine bssn_conformal_connection(mesh, u)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: dvar(:,:,:), dgt(:,:,:,:,:)
 real(dp) :: gt(3, 3), gti(3, 3), dg(3, 3, 3), gam(3)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, c, a, b, l, m

 mesh%u = u
 call mesh%fill_ghosts()
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(dgt(imin:imax, jmin:jmax, kmin:kmax, 6, 3))
 do c = 1, 6
    call fd_ddx(mesh, ivar_gxx + c - 1, dvar)
    dgt(:, :, :, c, 1) = dvar
    call fd_ddy(mesh, ivar_gxx + c - 1, dvar)
    dgt(:, :, :, c, 2) = dvar
    call fd_ddz(mesh, ivar_gxx + c - 1, dvar)
    dgt(:, :, :, c, 3) = dvar
 enddo

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          ! unpack the symmetric conformal metric and its derivatives dg(a,b,l) = d_l gt_ab
          c = 0
          do a = 1, 3
             do b = a, 3
                gt(a, b) = u(i, j, k, ivar_gxx + c)
                gt(b, a) = gt(a, b)
                dg(a, b, :) = dgt(i, j, k, c + 1, :)
                dg(b, a, :) = dg(a, b, :)
                c = c + 1
             enddo
          enddo
          call invert_sym3(gt, gti)
          gam = 0._dp
          do m = 1, 3
             do l = 1, 3
                do b = 1, 3
                   do a = 1, 3
                      gam(m) = gam(m) + gti(m, l) * gti(a, b) * (dg(l, b, a) - 0.5_dp * dg(a, b, l))
                   enddo
                enddo
             enddo
          enddo
          u(i, j, k, ivar_Gamx) = gam(1)
          u(i, j, k, ivar_Gamy) = gam(2)
          u(i, j, k, ivar_Gamz) = gam(3)
       enddo
    enddo
 enddo

end subroutine bssn_conformal_connection

!----------------------------------------------------------------
!+
!  Export 4-metric grid for Phantom / GRSPH coupling
!+
!----------------------------------------------------------------
subroutine evolve_bssn_export_spacetime_grid(mesh, t, u, grid)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 type(spacetime_grid_type), intent(inout) :: grid
 real(dp) :: gcov(0:3, 0:3), gcon(0:3, 0:3), chi, alpha
 real(dp) :: beta(3), g3(3, 3)
 integer :: i, j, k, mu, nu

 call spacetime_grid_allocate(grid, mesh%nx, mesh%ny, mesh%nz, &
      mesh%dx, mesh%dy, mesh%dz, mesh%x0, mesh%y0, mesh%z0)

 do k = 1, mesh%nz
    do j = 1, mesh%ny
       do i = 1, mesh%nx
          chi = u(i, j, k, ivar_chi)
          alpha = u(i, j, k, ivar_alpha)
          beta(1) = u(i, j, k, ivar_betax)
          beta(2) = u(i, j, k, ivar_betay)
          beta(3) = u(i, j, k, ivar_betaz)
          g3(1, 1) = u(i, j, k, ivar_gxx) / chi
          g3(2, 2) = u(i, j, k, ivar_gyy) / chi
          g3(3, 3) = u(i, j, k, ivar_gzz) / chi
          g3(1, 2) = u(i, j, k, ivar_gxy) / chi
          g3(1, 3) = u(i, j, k, ivar_gxz) / chi
          g3(2, 3) = u(i, j, k, ivar_gyz) / chi
          g3(2, 1) = g3(1, 2)
          g3(3, 1) = g3(1, 3)
          g3(3, 2) = g3(2, 3)

          gcov = 0._dp
          gcov(0, 0) = -alpha*alpha + beta(1)*beta(1)*g3(1, 1) &
               + beta(2)*beta(2)*g3(2, 2) + beta(3)*beta(3)*g3(3, 3) &
               + 2._dp*(beta(1)*beta(2)*g3(1, 2) + beta(1)*beta(3)*g3(1, 3) + beta(2)*beta(3)*g3(2, 3))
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

end subroutine evolve_bssn_export_spacetime_grid

end module evolve_bssn
