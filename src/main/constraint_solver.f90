!--------------------------------------------------------------------------!
! NR code: initial data satisfying the Einstein constraints for matter     !
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module constraint_solver
!
! Initial data on a periodic grid that satisfy the Hamiltonian and
! momentum constraints for dust-like matter given by its coordinate
! densities D = sqrt(gamma) rho W (the conserved density) and
! P_i = D u_i, which do not depend on the metric.
!
! The conformal transverse-traceless decomposition (York 1973) is used,
! with a conformally flat metric and a prescribed mean curvature K:
!   gamma_ij = chi^-1 delta_ij,   K_ij = chi^(1/2) Abar_ij + (K/3) gamma_ij,
!   Abar_ij  = d_i W_j + d_j W_i - (2/3) delta_ij d_k W^k
! so that E = D W chi^(3/2) and S_i = P_i chi^(3/2). Two slicings are
! available, with K = K0/alpha for a constant K0:
!   islice_cmc:  alpha = 1, constant mean curvature, for which the momentum
!                constraint d_j Abar_ij = 8 pi P_i does not depend on chi
!   islice_long: alpha = sqrt(2 - 1/chi), so that alpha^2 gamma_xx = 1 as in
!                the longitudinal gauge, and uniform expansion alpha K; this
!                is the slice of linear perturbation theory in longitudinal
!                gauge (K = -3 H/alpha), so particle data set up from it
!                stay in the growing mode
! The constant K0 is fixed by the mean of the Hamiltonian constraint (the
! nonlinear Friedmann equation) and the mean of chi stays at its initial value.
!
! The residuals are those of the code's own discrete BSSN constraints, so
! the data satisfy the constraints as the evolution measures them. If the
! host code provides T_munu for a given metric (e.g. deposited from
! particles), it is used at each iteration in place of the dust T_munu
! built from D and P_i, so that the constraints also hold for the matter
! source the evolution will see. Each
! iteration is a Newton step with the linearised flat-space operators
!   dH/dchi = 2 del^2 - c,   dM/dW = del^2 + (1/3) grad div,
! (c = 24 pi E, plus (2/3) K0^2 for islice_long) inverted exactly in
! Fourier space using the symbols of the finite difference stencils (so
! the linear part of the update is exact).
!
! :References: York (1973), J. Math. Phys. 14, 456
!
 use kinds, only: dp
 use matter_source, only: tmunu_func
 implicit none

 real(dp), parameter :: pi = acos(-1._dp)

 integer, parameter, public :: islice_cmc = 0, islice_long = 1

 public :: solve_constraints

 private

contains

!----------------------------------------------------------------
!+
!  Solve the constraints for the densities dens = D and mom = P_i on
!  the periodic grid of the mesh, for the given slicing, returning the
!  lapse alpha, 3-metric g3, extrinsic curvature kij, the constant
!  K0 = alpha K, the number of iterations and the final L1 norms of H
!  and |M| relative to 16 pi <E> and 8 pi <|S|>. The norm of M excludes
!  the modes in the null space of the centred difference (all wavenumbers
!  zero or at the Nyquist frequency), which no initial data can remove:
!  the matter must not have power at the grid scale for M to vanish. With get_tmunu, the
!  matter source is the host's T_munu at time t for each trial metric
!+
!----------------------------------------------------------------
subroutine solve_constraints(n, dx, origin, fdorder, islice, dens, mom, tol, maxiter, &
                             alpha, g3, kij, kmean, niter, hrel, mrel, ierr, t, get_tmunu)
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use conformal_layout, only: iconf_bssn, conformal_nvars
 use matter_source, only: clear_tmunu_source
 integer, intent(in) :: n(3), fdorder, islice, maxiter
 real(dp), intent(in) :: dx(3), origin(3), dens(:,:,:), mom(:,:,:,:), tol
 real(dp), intent(out) :: alpha(:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), kmean, hrel, mrel
 integer, intent(out) :: niter, ierr
 real(dp), intent(in), optional :: t
 procedure(tmunu_func), optional :: get_tmunu
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: chi(:,:,:), w(:,:,:,:), abar(:,:,:,:,:), con(:,:,:,:), u(:,:,:,:), pmom(:,:,:,:)
 real(dp), allocatable :: mcon(:,:,:,:)
 real(dp) :: k2, emean, pmean, hprev, c
 integer :: iter

 ierr = 0
 call mesh_cartesian_init(mesh, nx=n(1), ny=n(2), nz=n(3), nghost=3, nvar=conformal_nvars(iconf_bssn), &
      dx=dx(1), dy=dx(2), dz=dx(3), x0=origin(1), y0=origin(2), z0=origin(3))
 call mesh%allocate_fields()
 allocate(u, mold=mesh%u)
 allocate(chi(n(1), n(2), n(3)), w(3, n(1), n(2), n(3)), abar(3, 3, n(1), n(2), n(3)))
 allocate(con(4, n(1), n(2), n(3)), mcon(3, n(1), n(2), n(3)))

 ! the momentum density without the modes the difference operator cannot
 ! source (including the mean, which must vanish on a periodic domain)
 pmom = mom
 call remove_null_modes(n, dx, fdorder, pmom)

 ! start from the homogeneous solution: chi = 1, W = 0, (2/3) K^2 = 16 pi <D>
 chi = 1._dp
 w = 0._dp
 k2 = 24._dp * pi * sum(dens) / size(dens)
 hprev = huge(1._dp)
 do iter = 1, maxiter
    niter = iter
    call trace_free_gradient(n, dx, fdorder, w, abar)
    call set_lapse(islice, chi, alpha)
    call set_adm(chi, abar, alpha, -sqrt(k2), g3, kij)
    if (present(get_tmunu) .and. present(t)) then
       call set_matter_host(t, dx, alpha, g3, get_tmunu, emean, pmean)
    else
       call set_matter(chi, alpha, dens, pmom, emean, pmean)
    endif
    call get_constraints(mesh, alpha, g3, kij, u, con)
    hrel = sum(abs(con(1, :, :, :))) / size(dens) / (16._dp * pi * emean)
    ! the momentum constraint without the modes that no W can change
    ! (each wavenumber zero or at the Nyquist frequency of the grid)
    mcon = con(2:4, :, :, :)
    call remove_null_modes(n, dx, fdorder, mcon)
    mrel = sum(sqrt(sum(mcon**2, dim=1))) / size(dens) / (8._dp * pi * pmean)
    ! stop at the tolerance, or when a small residual stops decreasing
    ! (round-off, e.g. in the trace K when the momenta are tiny)
    if (max(hrel, mrel) < tol) exit
    if (max(hrel, mrel) > 0.9_dp * hprev .and. max(hrel, mrel) < 1.e-8_dp) exit
    hprev = max(hrel, mrel)
    ! Newton updates: K0 from the mean of H, which depends on K0^2 through
    ! (2/3) K0^2/alpha^2, then chi and W from the residuals
    k2 = k2 - sum(con(1, :, :, :)) / sum(2._dp / (3._dp * alpha**2))
    c = 24._dp * pi * emean
    if (islice == islice_long) c = c + 2._dp / 3._dp * k2
    call update_chi(n, dx, fdorder, con(1, :, :, :), c, chi)
    call update_w(n, dx, fdorder, con(2:4, :, :, :), w)
 enddo
 kmean = -sqrt(k2)
 ! flag a failure only if the residual is far from round-off
 if (max(hrel, mrel) > max(100._dp * tol, 1.e-8_dp)) ierr = 1

 call clear_tmunu_source()
 call mesh_cartesian_destroy(mesh)

end subroutine solve_constraints

!----------------------------------------------------------------
!+
!  lapse of the slicing: 1 for constant mean curvature, sqrt(2 - 1/chi)
!  (alpha^2 gamma_xx = 1) for the longitudinal-gauge slice
!+
!----------------------------------------------------------------
subroutine set_lapse(islice, chi, alpha)
 integer, intent(in) :: islice
 real(dp), intent(in) :: chi(:,:,:)
 real(dp), intent(out) :: alpha(:,:,:)

 if (islice == islice_long) then
    alpha = sqrt(2._dp - 1._dp / chi)
 else
    alpha = 1._dp
 endif

end subroutine set_lapse

!----------------------------------------------------------------
!+
!  3-metric and extrinsic curvature from chi, Abar_ij and the mean
!  curvature K = kmean/alpha
!+
!----------------------------------------------------------------
subroutine set_adm(chi, abar, alpha, kmean, g3, kij)
 real(dp), intent(in) :: chi(:,:,:), abar(:,:,:,:,:), alpha(:,:,:), kmean
 real(dp), intent(out) :: g3(:,:,:,:,:), kij(:,:,:,:,:)
 integer :: i, j, k, a

 !$omp parallel do default(shared) collapse(2) private(i, j, k, a)
 do k = 1, size(chi, 3)
    do j = 1, size(chi, 2)
       do i = 1, size(chi, 1)
          g3(:, :, i, j, k) = 0._dp
          do a = 1, 3
             g3(a, a, i, j, k) = 1._dp / chi(i, j, k)
          enddo
          kij(:, :, i, j, k) = sqrt(chi(i, j, k)) * abar(:, :, i, j, k) &
               + kmean / (3._dp * alpha(i, j, k)) * g3(:, :, i, j, k)
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine set_adm

!----------------------------------------------------------------
!+
!  T_munu of dust with coordinate densities D and P_i in the metric
!  with lapse alpha, zero shift and gamma_ij = chi^-1 delta_ij, set as the
!  matter source; returns the mean energy density and magnitude of the
!  momentum density
!+
!----------------------------------------------------------------
subroutine set_matter(chi, alpha, dens, mom, emean, smean)
 use matter_source, only: set_tmunu_source
 real(dp), intent(in) :: chi(:,:,:), alpha(:,:,:), dens(:,:,:), mom(:,:,:,:)
 real(dp), intent(out) :: emean, smean
 real(dp), allocatable :: tmunu(:,:,:,:,:)
 real(dp) :: ui(3), wlor, vol
 integer :: i, j, k, a

 allocate(tmunu(0:3, 0:3, size(chi, 1), size(chi, 2), size(chi, 3)))
 !$omp parallel do default(shared) collapse(2) private(i, j, k, a, ui, wlor, vol)
 do k = 1, size(chi, 3)
    do j = 1, size(chi, 2)
       do i = 1, size(chi, 1)
          ! u_i, the Lorentz factor W = sqrt(1 + gamma^ij u_i u_j) and 1/sqrt(gamma)
          ui = mom(:, i, j, k) / dens(i, j, k)
          wlor = sqrt(1._dp + chi(i, j, k) * dot_product(ui, ui))
          vol = chi(i, j, k)**1.5_dp
          ! T_00 = alpha^2 E, T_0i = -alpha S_i for zero shift
          tmunu(0, 0, i, j, k) = alpha(i, j, k)**2 * dens(i, j, k) * wlor * vol
          tmunu(0, 1:3, i, j, k) = -alpha(i, j, k) * mom(:, i, j, k) * vol
          tmunu(1:3, 0, i, j, k) = tmunu(0, 1:3, i, j, k)
          do a = 1, 3
             tmunu(a, 1:3, i, j, k) = mom(a, i, j, k) * ui * vol / wlor
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 call set_tmunu_source(tmunu)
 call matter_means(tmunu, alpha, emean, smean)

end subroutine set_matter

!----------------------------------------------------------------
!+
!  T_munu from the host for the 4-metric with lapse alpha, zero shift
!  and 3-metric g3 on the grid (with its spatial derivatives), set as
!  the matter source; returns the mean energy density and magnitude of
!  the momentum density
!+
!----------------------------------------------------------------
subroutine set_matter_host(t, dx, alpha, g3, get_tmunu, emean, smean)
 use matter_source, only: set_tmunu_source
 use spacetime_grid, only: fill_metric_derivs
 real(dp), intent(in) :: t, dx(3), alpha(:,:,:), g3(:,:,:,:,:)
 procedure(tmunu_func) :: get_tmunu
 real(dp), intent(out) :: emean, smean
 real(dp), allocatable :: gcov(:,:,:,:,:), dgcov(:,:,:,:,:,:), tmunu(:,:,:,:,:)
 integer :: n(3)

 n = shape(alpha)
 allocate(gcov(0:3, 0:3, n(1), n(2), n(3)), dgcov(0:3, 0:3, 3, n(1), n(2), n(3)))
 allocate(tmunu(0:3, 0:3, n(1), n(2), n(3)))
 gcov = 0._dp
 gcov(0, 0, :, :, :) = -alpha**2
 gcov(1:3, 1:3, :, :, :) = g3
 call fill_metric_derivs(n, dx, [.true., .true., .true.], gcov, dgcov)
 call get_tmunu(t, gcov, dgcov, tmunu)
 call set_tmunu_source(tmunu)
 call matter_means(tmunu, alpha, emean, smean)

end subroutine set_matter_host

!----------------------------------------------------------------
!+
!  mean energy density E = T_00/alpha^2 and magnitude of the momentum
!  density |S_i| = |T_0i|/alpha over the grid (zero shift)
!+
!----------------------------------------------------------------
subroutine matter_means(tmunu, alpha, emean, smean)
 real(dp), intent(in) :: tmunu(0:, 0:, :, :, :), alpha(:,:,:)
 real(dp), intent(out) :: emean, smean

 emean = sum(tmunu(0, 0, :, :, :) / alpha**2) / size(alpha)
 smean = max(sum(sqrt(sum(tmunu(0, 1:3, :, :, :)**2, dim=1)) / alpha) / size(alpha), tiny(1._dp))

end subroutine matter_means

!----------------------------------------------------------------
!+
!  discrete BSSN constraints (H, M^i) of the ADM data on the mesh (the
!  lapse converts T_munu to the 3+1 matter sources)
!+
!----------------------------------------------------------------
subroutine get_constraints(mesh, alpha, g3, kij, u, con)
 use mesh_cartesian, only: cartesian_mesh
 use conformal_layout, only: iconf_bssn
 use evolve_conformal, only: conformal_from_adm, conformal_connection, conformal_constraints
 type(cartesian_mesh), intent(inout) :: mesh
 real(dp), intent(in) :: alpha(:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:)
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: con(:,:,:,:)
 real(dp), allocatable :: beta(:,:,:,:)
 real(dp) :: cnorm

 allocate(beta(3, size(con, 2), size(con, 3), size(con, 4)))
 beta = 0._dp
 u = 0._dp
 call conformal_from_adm(mesh, 0._dp, alpha, beta, g3, u, kij)
 call conformal_connection(mesh, u)
 call conformal_constraints(iconf_bssn, mesh, 0._dp, u, cnorm, fields=con)

end subroutine get_constraints

!----------------------------------------------------------------
!+
!  Abar_ij = D_i W_j + D_j W_i - (2/3) delta_ij D_k W^k with the
!  finite difference first derivative D (applied in Fourier space)
!+
!----------------------------------------------------------------
subroutine trace_free_gradient(n, dx, fdorder, w, abar)
 use utils_dft, only: dft_3d
 integer, intent(in) :: n(3), fdorder
 real(dp), intent(in) :: dx(3), w(:,:,:,:)
 real(dp), intent(out) :: abar(:,:,:,:,:)
 complex(dp), allocatable :: wk(:,:,:,:), ak(:,:,:)
 complex(dp) :: dw(3, 3), divw
 integer :: i, j, k, a, b

 allocate(wk(3, n(1), n(2), n(3)), ak(n(1), n(2), n(3)))
 do a = 1, 3
    ak = cmplx(w(a, :, :, :), 0._dp, kind=dp)
    call dft_3d(ak, -1)
    wk(a, :, :, :) = ak
 enddo
 do b = 1, 3
    do a = b, 3
       !$omp parallel do default(shared) collapse(2) private(i, j, k, dw, divw)
       do k = 1, n(3)
          do j = 1, n(2)
             do i = 1, n(1)
                call grad_k(i, j, k, n, dx, fdorder, wk(:, i, j, k), dw)
                divw = dw(1, 1) + dw(2, 2) + dw(3, 3)
                ak(i, j, k) = dw(a, b) + dw(b, a)
                if (a == b) ak(i, j, k) = ak(i, j, k) - 2._dp / 3._dp * divw
             enddo
          enddo
       enddo
       !$omp end parallel do
       call dft_3d(ak, 1)
       abar(a, b, :, :, :) = real(ak, kind=dp) / product(n)
       abar(b, a, :, :, :) = abar(a, b, :, :, :)
    enddo
 enddo

end subroutine trace_free_gradient

!----------------------------------------------------------------
!+
!  Fourier-space gradient dw(i,a) = D_i w_a of a vector at mode (i,j,k)
!+
!----------------------------------------------------------------
subroutine grad_k(i, j, k, n, dx, fdorder, wk, dw)
 integer, intent(in) :: i, j, k, n(3), fdorder
 real(dp), intent(in) :: dx(3)
 complex(dp), intent(in) :: wk(3)
 complex(dp), intent(out) :: dw(3, 3)
 real(dp) :: s1(3)
 integer :: a

 call fd_symbols(i, j, k, n, dx, fdorder, s1)
 do a = 1, 3
    dw(:, a) = cmplx(0._dp, s1, kind=dp) * wk(a)
 enddo

end subroutine grad_k

!----------------------------------------------------------------
!+
!  Newton update of chi from the Hamiltonian constraint residual h,
!  inverting 2 del^2 - c in Fourier space (the zero mode is kept fixed)
!+
!----------------------------------------------------------------
subroutine update_chi(n, dx, fdorder, h, c, chi)
 use utils_dft, only: dft_3d
 integer, intent(in) :: n(3), fdorder
 real(dp), intent(in) :: dx(3), h(:,:,:), c
 real(dp), intent(inout) :: chi(:,:,:)
 complex(dp), allocatable :: hk(:,:,:)
 real(dp) :: s1(3), s2(3)
 integer :: i, j, k

 allocate(hk(n(1), n(2), n(3)))
 hk = cmplx(h, 0._dp, kind=dp)
 call dft_3d(hk, -1)
 !$omp parallel do default(shared) collapse(2) private(i, j, k, s1, s2)
 do k = 1, n(3)
    do j = 1, n(2)
       do i = 1, n(1)
          call fd_symbols(i, j, k, n, dx, fdorder, s1, s2)
          if (i == 1 .and. j == 1 .and. k == 1) then
             hk(i, j, k) = 0._dp
          else
             hk(i, j, k) = hk(i, j, k) / (2._dp * sum(s2) + c)
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do
 call dft_3d(hk, 1)
 chi = chi + real(hk, kind=dp) / product(n)

end subroutine update_chi

!----------------------------------------------------------------
!+
!  Newton update of W from the momentum constraint residual m, with
!  the inverse of -(D^2 + (1/3) D D.) for the difference operator D:
!  dW = (I - s s^T / 4 |s|^2) m / |s|^2 (modes with s = 0 are null)
!+
!----------------------------------------------------------------
subroutine update_w(n, dx, fdorder, m, w)
 use utils_dft, only: dft_3d
 integer, intent(in) :: n(3), fdorder
 real(dp), intent(in) :: dx(3), m(:,:,:,:)
 real(dp), intent(inout) :: w(:,:,:,:)
 complex(dp), allocatable :: mk(:,:,:,:), ak(:,:,:)
 complex(dp) :: sm
 real(dp) :: s1(3), ss
 integer :: i, j, k, a

 allocate(mk(3, n(1), n(2), n(3)), ak(n(1), n(2), n(3)))
 do a = 1, 3
    ak = cmplx(m(a, :, :, :), 0._dp, kind=dp)
    call dft_3d(ak, -1)
    mk(a, :, :, :) = ak
 enddo
 !$omp parallel do default(shared) collapse(2) private(i, j, k, s1, ss, sm)
 do k = 1, n(3)
    do j = 1, n(2)
       do i = 1, n(1)
          call fd_symbols(i, j, k, n, dx, fdorder, s1)
          ss = dot_product(s1, s1)
          if (ss > 1.e-12_dp * maxval(1._dp / dx**2)) then
             sm = dot_product(s1, mk(:, i, j, k))
             mk(:, i, j, k) = (mk(:, i, j, k) - 0.25_dp * s1 * sm / ss) / ss
          else
             mk(:, i, j, k) = 0._dp
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do
 do a = 1, 3
    ak = mk(a, :, :, :)
    call dft_3d(ak, 1)
    w(a, :, :, :) = w(a, :, :, :) + real(ak, kind=dp) / product(n)
 enddo

end subroutine update_w

!----------------------------------------------------------------
!+
!  remove from each component of the vector field f the Fourier modes in
!  the null space of the centred first difference (each wavenumber zero
!  or at the Nyquist frequency), which no vector potential can produce
!+
!----------------------------------------------------------------
subroutine remove_null_modes(n, dx, fdorder, f)
 use utils_dft, only: dft_3d
 integer, intent(in) :: n(3), fdorder
 real(dp), intent(in) :: dx(3)
 real(dp), intent(inout) :: f(:,:,:,:)
 complex(dp), allocatable :: fk(:,:,:)
 real(dp) :: s1(3)
 integer :: i, j, k, a

 allocate(fk(n(1), n(2), n(3)))
 do a = 1, size(f, 1)
    fk = cmplx(f(a, :, :, :), 0._dp, kind=dp)
    call dft_3d(fk, -1)
    !$omp parallel do default(shared) collapse(2) private(i, j, k, s1)
    do k = 1, n(3)
       do j = 1, n(2)
          do i = 1, n(1)
             call fd_symbols(i, j, k, n, dx, fdorder, s1)
             if (dot_product(s1, s1) <= 1.e-12_dp * maxval(1._dp / dx**2)) fk(i, j, k) = 0._dp
          enddo
       enddo
    enddo
    !$omp end parallel do
    call dft_3d(fk, 1)
    f(a, :, :, :) = real(fk, kind=dp) / product(n)
 enddo

end subroutine remove_null_modes

!----------------------------------------------------------------
!+
!  Fourier symbols of the centred finite differences at mode (i,j,k):
!  the first derivative is i s1 and the second derivative -s2, per
!  direction, for fd order 2 or 4
!+
!----------------------------------------------------------------
pure subroutine fd_symbols(i, j, k, n, dx, fdorder, s1, s2)
 use utils_dft, only: wavenumber
 integer, intent(in) :: i, j, k, n(3), fdorder
 real(dp), intent(in) :: dx(3)
 real(dp), intent(out) :: s1(3)
 real(dp), intent(out), optional :: s2(3)
 real(dp) :: kh(3)
 integer :: d

 kh(1) = wavenumber(i, n(1), dx(1)) * dx(1)
 kh(2) = wavenumber(j, n(2), dx(2)) * dx(2)
 kh(3) = wavenumber(k, n(3), dx(3)) * dx(3)
 do d = 1, 3
    if (fdorder == 2) then
       s1(d) = sin(kh(d)) / dx(d)
       if (present(s2)) s2(d) = (2._dp - 2._dp * cos(kh(d))) / dx(d)**2
    else
       s1(d) = (8._dp * sin(kh(d)) - sin(2._dp * kh(d))) / (6._dp * dx(d))
       if (present(s2)) s2(d) = (30._dp - 32._dp * cos(kh(d)) + 2._dp * cos(2._dp * kh(d))) / (12._dp * dx(d)**2)
    endif
 enddo

end subroutine fd_symbols

end module constraint_solver
