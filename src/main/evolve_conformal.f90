!--------------------------------------------------------------------------!
! NR code — evolution with the conformal formulations (BSSN, Z4c, CCZ4)
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module evolve_conformal
!
! Evolution of the conformal (BSSN-family) formulations chi-BSSN, Z4c and
! CCZ4, which share their variables (see conformal_layout), their spatial
! discretisation and a common kernel interface (see conformal_c). The
! formulation is passed as an argument (iconf_bssn, iconf_z4c, iconf_ccz4).
! Spatial derivatives use fd_operators at nr_options%fd_order.
!
! :References: Alcubierre (2008); Hilditch et al. (2013) PRD 88, 084057;
!              Alic et al. (2012) PRD 85, 064040
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, bssn_eta, lapse_gauge, harmonic_f,
!                      kappa1, kappa2, kappa3, shift_gauge, shift_coeff,
!                      upwind_advection, chi_floor
!
! :Dependencies: kinds, mesh_base, fd_operators, dissipation, conformal_layout, conformal_c,
!                matter_source, matrix_utils, metric_analytic, geom_c, spacetime_grid,
!                nr_options, gauge_prescribed, boundary_conditions, boundary_radiative
!
 use kinds, only: dp
 use omp_lib, only: omp_in_parallel
 use mesh_base, only: mesh_type, mesh_interior_limits
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_hessian, fd_active_order, fd_rmax, &
      fd_stencil_d1, fd_stencil_d2, fd_stencil_lopsided, fd_slab, fd_slab_mixed
 use dissipation, only: ko_stencil
 use conformal_layout
 use conformal_c, only: conformal_rhs_point, conformal_constraints_point
 use matter_source, only: point_matter
 use matrix_utils, only: invert_sym3
 use metric_analytic, only: metric_schwarzschild_gcov, metric_brill_lindquist_gcov
 use geom_c, only: geom_inverse_metric
 use spacetime_grid, only: spacetime_grid_type, spacetime_grid_allocate, spacetime_grid_sqrt_det
 use nr_options, only: fd_order, eps_diss, bssn_eta, lapse_gauge_id, lapse_id_prescribed, harmonic_f, &
      kappa1, kappa2, kappa3, shift_gauge_id, shift_id_puncture, shift_coeff, upwind_advection, &
      chi_floor
 use gauge_prescribed, only: fill_prescribed_lapse_rate
 use boundary_conditions, only: bc_set_analytic
 use boundary_radiative, only: radiative_rhs
 implicit none

 public :: conformal_init_minkowski
 public :: conformal_init_schwarzschild
 public :: conformal_schwarzschild_at
 public :: conformal_register_schwarzschild_bc
 public :: conformal_init_brill_lindquist
 public :: conformal_brill_lindquist_at
 public :: conformal_register_brill_lindquist_bc
 public :: conformal_rhs
 public :: conformal_constraints
 public :: conformal_to_adm
 public :: conformal_from_adm
 public :: conformal_connection
 public :: conformal_export_spacetime_grid
 public :: conformal_max_expansion
 public :: conformal_puncture_state
 public :: conformal_enforce_algebraic

 private

 ! fields whose second derivatives the kernels need: chi, alpha, gt_ij, beta^i
 integer, parameter :: nhess = 11
 integer, parameter :: hess_vars(nhess) = [ivar_chi, ivar_alpha, ivar_gxx, ivar_gxy, ivar_gxz, &
      ivar_gyy, ivar_gyz, ivar_gzz, ivar_betax, ivar_betay, ivar_betaz]

contains

!----------------------------------------------------------------
!+
!  Flat Minkowski data on the mesh interior
!+
!----------------------------------------------------------------
subroutine conformal_init_minkowski(mesh, u)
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

end subroutine conformal_init_minkowski

!----------------------------------------------------------------
!+
!  Stationary isotropic Schwarzschild data (M=2)
!+
!----------------------------------------------------------------
subroutine conformal_init_schwarzschild(mesh, u)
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
          do iv = 1, size(u, 4)
             call conformal_schwarzschild_at(x, y, z, iv, u(i, j, k, iv))
          enddo
       enddo
    enddo
 enddo

end subroutine conformal_init_schwarzschild

!----------------------------------------------------------------
!+
!  Single variable of stationary isotropic Schwarzschild (M=2)
!  at a Cartesian point (for analytic outer boundary fill)
!+
!----------------------------------------------------------------
subroutine conformal_schwarzschild_at(x, y, z, ivar, val)
 real(dp), intent(in) :: x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: psi, alpha, chi
 real(dp) :: gcov(0:3, 0:3)

 call metric_schwarzschild_gcov(x, y, z, gcov)
 psi = gcov(1, 1)**0.25_dp
 alpha = sqrt(max(-gcov(0, 0), 0._dp))
 chi = psi**(-4._dp)

 ! conformally flat gtilde_ij = delta_ij, so Gammatilde^i = 0; K = Theta = 0
 select case (ivar)
 case (ivar_chi)
    val = chi
 case (ivar_gxx, ivar_gyy, ivar_gzz)
    val = 1._dp
 case (ivar_alpha)
    val = alpha
 case default
    val = 0._dp
 end select

end subroutine conformal_schwarzschild_at

!----------------------------------------------------------------
!+
!  Register Schwarzschild analytic outer BC for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine conformal_register_schwarzschild_bc()
 call bc_set_analytic(bc_schwarzschild_profile)
end subroutine conformal_register_schwarzschild_bc

!----------------------------------------------------------------
!+
!  Analytic boundary profile callback for boundary_conditions
!+
!----------------------------------------------------------------
subroutine bc_schwarzschild_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val

 call conformal_schwarzschild_at(x, y, z, ivar, val)

end subroutine bc_schwarzschild_profile

!----------------------------------------------------------------
!+
!  Time-symmetric Brill-Lindquist head-on data (two equal punctures)
!+
!----------------------------------------------------------------
subroutine conformal_init_brill_lindquist(mesh, u)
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
          do iv = 1, size(u, 4)
             call conformal_brill_lindquist_at(x, y, z, iv, u(i, j, k, iv))
          enddo
       enddo
    enddo
 enddo

end subroutine conformal_init_brill_lindquist

!----------------------------------------------------------------
!+
!  Single conformal variable of Brill-Lindquist data at a Cartesian point
!+
!----------------------------------------------------------------
subroutine conformal_brill_lindquist_at(x, y, z, ivar, val)
 real(dp), intent(in) :: x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val
 real(dp) :: psi, alpha, chi
 real(dp) :: gcov(0:3, 0:3)

 call metric_brill_lindquist_gcov(x, y, z, gcov)
 psi = gcov(1, 1)**0.25_dp
 alpha = sqrt(max(-gcov(0, 0), 0._dp))
 chi = psi**(-4._dp)
 ! conformally flat: Gammatilde^i = 0; K = Theta = 0
 select case (ivar)
 case (ivar_chi)
    val = chi
 case (ivar_gxx, ivar_gyy, ivar_gzz)
    val = 1._dp
 case (ivar_alpha)
    val = alpha
 case default
    val = 0._dp
 end select

end subroutine conformal_brill_lindquist_at

!----------------------------------------------------------------
!+
!  Register Brill-Lindquist analytic outer BC for Sommerfeld faces
!+
!----------------------------------------------------------------
subroutine conformal_register_brill_lindquist_bc()
 call bc_set_analytic(bc_brill_lindquist_profile)
end subroutine conformal_register_brill_lindquist_bc

subroutine bc_brill_lindquist_profile(mesh, t, x, y, z, ivar, val)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t, x, y, z
 integer, intent(in) :: ivar
 real(dp), intent(out) :: val

 call conformal_brill_lindquist_at(x, y, z, ivar, val)

end subroutine bc_brill_lindquist_profile

!----------------------------------------------------------------
!+
!  Constraint norm (L2 on interior) of H and M^i, and also of Theta and
!  Z^i for Z4c and CCZ4.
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
subroutine conformal_constraints(form, mesh, t, u, cnorm, r_excise, r_outer, hnorm, fields, mnorm)
 integer, intent(in) :: form
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: cnorm
 real(dp), intent(in), optional :: r_excise, r_outer
 real(dp), intent(out), optional :: hnorm
 ! optionally the constraints at each interior point, fields(1:ncon, i, j, k)
 real(dp), intent(out), optional :: fields(:, :, :, :)
 ! optionally the L1 norm (mean) of the magnitude of the momentum constraint
 real(dp), intent(out), optional :: mnorm
 real(dp), allocatable :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2chi(:,:,:,:,:)
 real(dp) :: state(conformal_maxvar), dstate(3, conformal_maxvar), con(conformal_maxcon)
 real(dp) :: d2gc(3, 3, 6), sumsq, sumh, summ, rexc, router, x, y, z, r, matter_pt(10)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, n, nvar, ncon, c

 nvar = conformal_nvars(form)
 ncon = conformal_ncon(form)
 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 call gather_fd_derivs(mesh, nvar, du, d2g, d2chi)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 rexc = 0._dp
 if (present(r_excise)) rexc = r_excise
 router = huge(1._dp)
 if (present(r_outer)) router = r_outer

 ! true L2 (root-mean-square) norm over all interior points, as documented above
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
          state(1:nvar) = u(i, j, k, 1:nvar)
          call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
          dstate(:, 1:nvar) = transpose(du(i, j, k, 1:nvar, :))
          do c = 1, 6
             d2gc(:, :, c) = d2g(i, j, k, c, :, :)
          enddo
          call conformal_constraints_point(form, state(1:nvar), dstate(:, 1:nvar), d2gc, &
               d2chi(i, j, k, :, :), matter_pt, con(1:ncon))
          if (present(fields)) fields(1:ncon, i, j, k) = con(1:ncon)
          sumsq = sumsq + sum(con(1:ncon)**2)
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

end subroutine conformal_constraints

!----------------------------------------------------------------
!+
!  Gather centred FD derivatives of the evolved fields on the mesh interior
!+
!----------------------------------------------------------------
subroutine gather_fd_derivs(mesh, nvar, du, d2g, d2chi, d2alpha, d2beta)
 class(mesh_type), intent(in) :: mesh
 integer, intent(in) :: nvar
 real(dp), allocatable, intent(out) :: du(:,:,:,:,:), d2g(:,:,:,:,:,:), d2chi(:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2alpha(:,:,:,:,:)
 real(dp), allocatable, intent(out), optional :: d2beta(:,:,:,:,:,:)
 real(dp), allocatable :: dvar(:,:,:), d2tmp(:,:,:,:,:)
 integer :: imin, imax, jmin, jmax, kmin, kmax, iv, c

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 allocate(du(imin:imax, jmin:jmax, kmin:kmax, 1:nvar, 1:3))
 allocate(d2g(imin:imax, jmin:jmax, kmin:kmax, 1:6, 1:3, 1:3))
 allocate(d2chi(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))
 allocate(d2tmp(imin:imax, jmin:jmax, kmin:kmax, 1:3, 1:3))

 do iv = 1, nvar
    call fd_ddx(mesh, iv, dvar)
    du(:, :, :, iv, 1) = dvar
    call fd_ddy(mesh, iv, dvar)
    du(:, :, :, iv, 2) = dvar
    call fd_ddz(mesh, iv, dvar)
    du(:, :, :, iv, 3) = dvar
 enddo

 call fd_hessian(mesh, ivar_chi, d2chi)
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
!  RHS on the mesh: FD derivatives, upwinding and dissipation computed
!  on slabs of nodes from the state with ghosts, then the C kernel per node
!+
!----------------------------------------------------------------
subroutine conformal_rhs(form, mesh, t, u, dudt)
 integer, intent(in) :: form
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: dalpha_prescribed(:,:,:)
 real(dp) :: state(conformal_maxvar), dstate(3, conformal_maxvar), rhs_pt(conformal_maxvar), h(3)
 real(dp) :: d2gc(3, 3, 6), d2bc(3, 3, 3), d2chi(3, 3), d2alpha(3, 3), matter_pt(10), kappa(3), prescribed_rate
 ! derivative terms on one slab of planes ka..kb (see slab_terms)
 real(dp), allocatable :: dl(:,:,:,:,:), upw(:,:,:,:), diss(:,:,:,:), d2(:,:,:,:,:)
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, lapse_code, nvar, c, lo, order, r
 integer :: nk, islab, ka, kb
 logical :: use_prescribed_lapse, puncture_shift

 nvar = conformal_nvars(form)
 kappa = [kappa1, kappa2, kappa3]
 if (allocated(mesh%u)) mesh%u = u
 call mesh%fill_ghosts()
 dudt = 0._dp
 lapse_code = lapse_gauge_id()
 puncture_shift = (shift_gauge_id() == shift_id_puncture)
 use_prescribed_lapse = (lapse_code == lapse_id_prescribed)
 order = fd_active_order()
 r = stencil_width(mesh%nghost, order)
 lo = 1 - mesh%nghost
 h = [mesh%dx, mesh%dy, mesh%dz]
 if (use_prescribed_lapse) then
    allocate(dalpha_prescribed(1-mesh%nghost:mesh%nx+mesh%nghost, &
         1-mesh%nghost:mesh%ny+mesh%nghost, 1-mesh%nghost:mesh%nz+mesh%nghost))
    call fill_prescribed_lapse_rate(mesh, t, dalpha_prescribed)
 endif
 prescribed_rate = 0._dp
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 ! slabs of nk planes of at most ~512 nodes (a whole refined block, or one
 ! plane of a large mesh), whose derivative arrays stay in cache
 nk = max(1, min(kmax - kmin + 1, 512/((imax - imin + 1)*(jmax - jmin + 1))))
 !$omp parallel default(shared) if(.not. omp_in_parallel()) &
 !$omp private(i, j, k, c, state, dstate, d2gc, d2bc, d2chi, d2alpha, matter_pt, rhs_pt, dl, upw, diss, d2, &
 !$omp islab, ka, kb) firstprivate(prescribed_rate)
 allocate(dl(imin:imax, jmin:jmax, nk, 3, nvar), upw(imin:imax, jmin:jmax, nk, nvar), &
          diss(imin:imax, jmin:jmax, nk, nvar), d2(imin:imax, jmin:jmax, nk, 6, nhess))
 !$omp do schedule(dynamic)
 do islab = 0, (kmax - kmin)/nk
    ka = kmin + islab*nk
    kb = min(ka + nk - 1, kmax)
    call slab_terms(mesh%u, lo, imin, imax, jmin, jmax, ka, kb, nvar, h, order, puncture_shift, &
                    dl(:, :, 1:kb-ka+1, :, 1:nvar), upw(:, :, 1:kb-ka+1, 1:nvar), &
                    diss(:, :, 1:kb-ka+1, 1:nvar), d2(:, :, 1:kb-ka+1, :, :))
    do k = ka, kb
       do j = jmin, jmax
          do i = imin, imax
             state(1:nvar) = u(i, j, k, 1:nvar)
             dstate(:, 1:nvar) = dl(i, j, k-ka+1, :, 1:nvar)
             if (chi_floor > 0._dp) state(ivar_chi) = max(state(ivar_chi), chi_floor)
             call point_matter(i, j, k, state(ivar_alpha), state(ivar_betax:ivar_betaz), matter_pt)
             d2chi = sym33(d2(i, j, k-ka+1, :, 1))
             d2alpha = sym33(d2(i, j, k-ka+1, :, 2))
             do c = 1, 6
                d2gc(:, :, c) = sym33(d2(i, j, k-ka+1, :, 2 + c))
             enddo
             do c = 1, 3
                d2bc(:, :, c) = sym33(d2(i, j, k-ka+1, :, 8 + c))
             enddo
             if (use_prescribed_lapse) prescribed_rate = dalpha_prescribed(i, j, k)
             call conformal_rhs_point(form, state(1:nvar), dstate(:, 1:nvar), d2gc, d2chi, &
                  d2alpha, d2bc, matter_pt, kappa, bssn_eta, lapse_code, harmonic_f, &
                  prescribed_rate, rhs_pt(1:nvar))
             if (puncture_shift) call puncture_shift_rhs(state, dstate, rhs_pt)
             dudt(i, j, k, 1:nvar) = rhs_pt(1:nvar) + upw(i, j, k-ka+1, 1:nvar) + diss(i, j, k-ka+1, 1:nvar)
          enddo
       enddo
    enddo
 enddo
 !$omp end do
 deallocate(dl, upw, diss, d2)
 !$omp end parallel

 if (use_prescribed_lapse) deallocate(dalpha_prescribed)

 ! outgoing waves through a radiative outer boundary towards flat space
 call radiative_rhs(mesh, conformal_flat_state(nvar), 1._dp, dudt)

end subroutine conformal_rhs

!----------------------------------------------------------------
!+
!  Conformal state of conformally flat, maximal puncture data with
!  conformal factor psi and K_ij = psi^-2 abar_ij (abar_ij trace-free),
!  with the pre-collapsed lapse alpha = psi^-2 and zero shift:
!  chi = psi^-4, gt_ij = delta_ij, K = 0, At_ij = psi^-6 abar_ij, Gt^i = 0
!+
!----------------------------------------------------------------
pure function conformal_puncture_state(psi, abar, nvar) result(u)
 real(dp), intent(in) :: psi, abar(3, 3)
 integer, intent(in) :: nvar
 real(dp) :: u(nvar)

 u = 0._dp
 u(ivar_chi) = psi**(-4)
 u([ivar_gxx, ivar_gyy, ivar_gzz]) = 1._dp
 u(ivar_Axx:ivar_Axx+5) = psi**(-6)*[abar(1, 1), abar(1, 2), abar(1, 3), abar(2, 2), abar(2, 3), abar(3, 3)]
 u(ivar_alpha) = psi**(-2)

end function conformal_puncture_state

!----------------------------------------------------------------
!+
!  State of flat space in Cartesian coordinates with unit lapse and zero
!  shift: chi = gt_ii = alpha = 1, everything else zero
!+
!----------------------------------------------------------------
pure function conformal_flat_state(nvar) result(u)
 integer, intent(in) :: nvar
 real(dp) :: u(nvar)

 u = 0._dp
 u([ivar_chi, ivar_gxx, ivar_gyy, ivar_gzz, ivar_alpha]) = 1._dp

end function conformal_flat_state

!----------------------------------------------------------------
!+
!  Enforce the algebraic constraints det(gt_ij) = 1 and gt^ij At_ij = 0
!  at the interior nodes of a mesh, and the floor chi >= chi_floor if
!  chi_floor > 0 (near punctures under-resolved chi can undershoot below
!  zero). The ghosts are refilled afterwards by the caller
!+
!----------------------------------------------------------------
subroutine conformal_enforce_algebraic(mesh)
 class(mesh_type), intent(inout) :: mesh
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 !$omp parallel do default(shared) collapse(2) private(i, j, k) if(.not. omp_in_parallel())
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call enforce_algebraic_point(mesh%u(i, j, k, :))
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine conformal_enforce_algebraic

!----------------------------------------------------------------
!+
!  Algebraic constraints at one node: gt_ij, At_ij and chi are scaled by
!  det(gt)^(-1/3), which leaves the physical metric gt_ij/chi and the
!  physical extrinsic curvature unchanged, then the trace of At_ij is
!  removed with the normalised conformal metric
!+
!----------------------------------------------------------------
pure subroutine enforce_algebraic_point(u)
 real(dp), intent(inout) :: u(:)
 real(dp) :: g(6), a(6), gi(6), det, fac, tr

 g = u(ivar_gxx:ivar_gxx+5)
 a = u(ivar_Axx:ivar_Axx+5)
 ! components ordered xx, xy, xz, yy, yz, zz
 gi(1) = g(4)*g(6) - g(5)**2
 gi(2) = g(3)*g(5) - g(2)*g(6)
 gi(3) = g(2)*g(5) - g(3)*g(4)
 gi(4) = g(1)*g(6) - g(3)**2
 gi(5) = g(2)*g(3) - g(1)*g(5)
 gi(6) = g(1)*g(4) - g(2)**2
 det = g(1)*gi(1) + g(2)*gi(2) + g(3)*gi(3)
 if (det <= 0._dp) return
 fac = det**(-1._dp/3._dp)
 g = fac*g
 a = fac*a
 u(ivar_chi) = fac*u(ivar_chi)
 if (chi_floor > 0._dp) u(ivar_chi) = max(u(ivar_chi), chi_floor)
 ! inverse of the normalised metric fac gt_ij: adj(gt)/(det fac) = fac^2 adj(gt)
 gi = fac**2*gi
 tr = gi(1)*a(1) + gi(4)*a(4) + gi(6)*a(6) + 2._dp*(gi(2)*a(2) + gi(3)*a(3) + gi(5)*a(5))
 u(ivar_gxx:ivar_gxx+5) = g
 u(ivar_Axx:ivar_Axx+5) = a - tr*g/3._dp

end subroutine enforce_algebraic_point

!----------------------------------------------------------------
!+
!  Moving-puncture Gamma-driver shift at a point,
!  d_t beta^i = beta^j d_j beta^i + shift_coeff Gt^i - eta beta^i,
!  replacing the integrated shift condition of the C kernel
!  (state and dstate(dir, var) as passed to the kernel)
!+
!----------------------------------------------------------------
pure subroutine puncture_shift_rhs(state, dstate, rhs)
 real(dp), intent(in) :: state(:), dstate(:, :)
 real(dp), intent(inout) :: rhs(:)
 integer :: d, ib

 do d = 1, 3
    ib = ivar_betax + d - 1
    rhs(ib) = dot_product(state(ivar_betax:ivar_betaz), dstate(1:3, ib)) &
            + shift_coeff*state(ivar_Gamx + d - 1) - bssn_eta*state(ib)
 enddo

end subroutine puncture_shift_rhs

!----------------------------------------------------------------
!+
!  Half-width of the stencil lines needed by the RHS: the centred
!  derivatives, and the upwinded advection and Kreiss-Oliger dissipation
!  (one node wider) when they are on; stops if the ghost layers are too thin
!+
!----------------------------------------------------------------
integer function stencil_width(nghost, order) result(r)
 integer, intent(in) :: nghost, order

 r = order / 2
 if (upwind_advection .or. eps_diss > 0._dp) r = r + 1
 if (nghost < r) then
    write(*,'(a,i0,a,i0)') ' ERROR: conformal_rhs needs nghost >= ', r, ', have ', nghost
    stop 1
 endif

end function stencil_width

!----------------------------------------------------------------
!+
!  Finite-difference terms of the RHS on the slab of nodes ia..ib,
!  ja..jb, ka..kb of the state with ghosts u(lo:,lo:,lo:,:), each
!  stencil applied over the whole slab: the centred first derivatives
!  du(i,j,k, dir, var); upw, the corrections that turn the centred
!  advection terms beta^k d_k u of the kernel into upwinded (lopsided)
!  ones, as needed for stable moving punctures (the shift itself only if
!  its equation has advection); diss, the Kreiss-Oliger dissipation; and
!  d2(i,j,k, c, n), the six components c (xx, xy, xz, yy, yz, zz) of the
!  Hessian of the n-th field of hess_vars
!+
!----------------------------------------------------------------
subroutine slab_terms(u, lo, ia, ib, ja, jb, ka, kb, nvar, h, order, advect_shift, du, upw, diss, d2)
 integer, intent(in) :: lo, ia, ib, ja, jb, ka, kb, nvar, order
 real(dp), intent(in) :: u(lo:, lo:, lo:, :), h(3)
 logical, intent(in) :: advect_shift
 real(dp), intent(out) :: du(ia:ib, ja:jb, ka:kb, 3, nvar), upw(ia:ib, ja:jb, ka:kb, nvar)
 real(dp), intent(out) :: diss(ia:ib, ja:jb, ka:kb, nvar), d2(ia:ib, ja:jb, ka:kb, 6, nhess)
 real(dp) :: w1(-fd_rmax:fd_rmax), w2(-fd_rmax:fd_rmax), wl(-fd_rmax:fd_rmax), wko(-fd_rmax:fd_rmax)
 real(dp) :: den1, den2, denl, denko
 real(dp), allocatable :: lp(:,:,:), lm(:,:,:), tmp(:,:,:)
 real(dp) :: bd
 integer :: iv, d, n, a, b, c, i, j, k
 logical :: upwind_var

 call fd_stencil_d1(order, w1, den1)
 call fd_stencil_d2(order, w2, den2)
 call fd_stencil_lopsided(order, wl, denl)
 call ko_stencil(order/2 + 1, wko, denko)
 allocate(lp(ia:ib, ja:jb, ka:kb), lm(ia:ib, ja:jb, ka:kb), tmp(ia:ib, ja:jb, ka:kb))
 upw = 0._dp
 diss = 0._dp
 do iv = 1, nvar
    upwind_var = upwind_advection .and. &
                 (advect_shift .or. iv < ivar_betax .or. iv > ivar_betaz)
    do d = 1, 3
       call fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, d, w1, 1._dp/(den1*h(d)), du(:, :, :, d, iv))
       if (upwind_var) then
          ! lopsided derivatives towards +x_d and -x_d, the one upwind of the
          ! shift at each node replacing the centred one
          call fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, d, wl, 1._dp/(denl*h(d)), lp)
          call fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, d, -wl(fd_rmax:-fd_rmax:-1), 1._dp/(denl*h(d)), lm)
          do k = ka, kb
             do j = ja, jb
                do i = ia, ib
                   bd = u(i, j, k, ivar_betax + d - 1)
                   if (bd < 0._dp) lp(i, j, k) = lm(i, j, k)
                   upw(i, j, k, iv) = upw(i, j, k, iv) + bd*(lp(i, j, k) - du(i, j, k, d, iv))
                enddo
             enddo
          enddo
       endif
       if (eps_diss > 0._dp) then
          call fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, d, wko, eps_diss/(denko*h(d)), tmp)
          diss(:, :, :, iv) = diss(:, :, :, iv) + tmp
       endif
    enddo
 enddo
 ! Hessians: diagonal from the second-derivative stencil, mixed as the
 ! product of the first-derivative stencils
 do n = 1, nhess
    iv = hess_vars(n)
    c = 0
    do a = 1, 3
       do b = a, 3
          c = c + 1
          if (a == b) then
             call fd_slab(u, lo, ia, ib, ja, jb, ka, kb, iv, a, w2, 1._dp/(den2*h(a)**2), d2(:, :, :, c, n))
          else
             call fd_slab_mixed(u, lo, ia, ib, ja, jb, ka, kb, iv, a, b, w1, 1._dp/(den1**2*h(a)*h(b)), &
                                d2(:, :, :, c, n))
          endif
       enddo
    enddo
 enddo

end subroutine slab_terms

!----------------------------------------------------------------
!+
!  Symmetric 3x3 matrix from its components xx, xy, xz, yy, yz, zz
!+
!----------------------------------------------------------------
pure function sym33(v) result(m)
 real(dp), intent(in) :: v(6)
 real(dp) :: m(3, 3)

 m(1, 1) = v(1)
 m(2, 1) = v(2)
 m(3, 1) = v(3)
 m(1, 2) = v(2)
 m(2, 2) = v(4)
 m(3, 2) = v(5)
 m(1, 3) = v(3)
 m(2, 3) = v(5)
 m(3, 3) = v(6)

end function sym33

!----------------------------------------------------------------
!+
!  Extract ADM (alpha, beta, g_ij) from the state
!+
!----------------------------------------------------------------
subroutine conformal_to_adm(mesh, t, u, alpha, beta, g3)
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

end subroutine conformal_to_adm

!----------------------------------------------------------------
!+
!  Populate the state from ADM variables (Theta = 0, so K and Khat agree);
!  Gammatilde^i is then set by conformal_connection
!+
!----------------------------------------------------------------
subroutine conformal_from_adm(mesh, t, alpha, beta, g3, u, kij)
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
          if (size(u, 4) >= ivar_theta) u(i, j, k, ivar_theta) = 0._dp
       enddo
    enddo
 enddo

end subroutine conformal_from_adm

!----------------------------------------------------------------
!+
!  Set the conformal connection functions from the conformal metric,
!  Gammatilde^i = gt^jk Gt^i_jk = gt^il gt^jk (d_j gt_lk - d_l gt_jk / 2),
!  using finite differences (ghost cells are filled first). For Z4c and
!  CCZ4 this is the evolved connection for Z_i = 0
!+
!----------------------------------------------------------------
subroutine conformal_connection(mesh, u)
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

end subroutine conformal_connection

!----------------------------------------------------------------
!+
!  Export 4-metric grid for Phantom / GRSPH coupling
!+
!----------------------------------------------------------------
subroutine conformal_export_spacetime_grid(mesh, t, u, grid)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 type(spacetime_grid_type), intent(inout) :: grid
 real(dp) :: gcov(0:3, 0:3), gcon(0:3, 0:3), chi, alpha
 real(dp) :: beta(3), g3(3, 3)
 integer :: i, j, k, mu, nu

 call spacetime_grid_allocate(grid, mesh%nx, mesh%ny, mesh%nz, &
      mesh%dx, mesh%dy, mesh%dz, mesh%x0, mesh%y0, mesh%z0)

 !$omp parallel do default(shared) collapse(2) &
 !$omp private(i, j, k, mu, nu, chi, alpha, beta, g3, gcov, gcon)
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
          gcov(0, 1:3) = matmul(g3, beta)
          gcov(1:3, 0) = gcov(0, 1:3)
          gcov(1:3, 1:3) = g3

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

end subroutine conformal_export_spacetime_grid

!----------------------------------------------------------------
!+
!  Largest volume expansion rate |alpha K| on the mesh interior,
!  with K = Khat + 2 Theta for Z4c
!+
!----------------------------------------------------------------
real(dp) function conformal_max_expansion(form, mesh, u)
 integer, intent(in) :: form
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 integer :: imin, imax, jmin, jmax, kmin, kmax

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 if (form == iconf_z4c) then
    conformal_max_expansion = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_alpha) * &
         (u(imin:imax, jmin:jmax, kmin:kmax, ivar_K) + 2._dp*u(imin:imax, jmin:jmax, kmin:kmax, ivar_theta))))
 else
    conformal_max_expansion = maxval(abs(u(imin:imax, jmin:jmax, kmin:kmax, ivar_alpha) * &
         u(imin:imax, jmin:jmax, kmin:kmax, ivar_K)))
 endif

end function conformal_max_expansion

end module evolve_conformal
