!--------------------------------------------------------------------------!
! NR code — tests of the adaptive mesh hierarchy
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_amr
!
! Tests of amr_hierarchy and amr_tagging:
!
!  - regridding builds properly nested levels from refinement spheres and
!    is idempotent; prolongation (new blocks and ghost cells) is exact for
!    polynomials of degree 5 in each direction and converges at 6th order
!    for a smooth field; restriction is exact injection;
!  - the curvature criterion refines a puncture-like profile down to the
!    deepest level at the centre;
!  - a gauge wave crossing a refined slab (BSSN, Berger-Oliger subcycling)
!    has the error of the unrefined run and converges at 4th order, i.e.
!    no reflections above the truncation error at the refinement boundaries;
!  - dust FLRW with a refined sphere stays uniform and follows a(eta),
!    also through nr_api with the dust source set block by block.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, amr_hierarchy, amr_tagging, nr_evolve, nr_options,
!                conformal_layout, matter_source, awa_initial_data, integrators, nr_api, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_sommerfeld
 use amr_hierarchy, only: amr_grid, amr_init, amr_destroy, amr_regrid, amr_fill_all, amr_restrict, &
      amr_advance, amr_dx, amr_covered, amr_maxlev, amr_block_ranges
 use amr_tagging, only: amr_tag_default, amr_set_sphere, amr_clear_tags, tag_curv_tol, ntag_vars, tag_vars
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_from_adm, evolve_connection
 use nr_options, only: lapse_gauge, harmonic_f, bssn_eta, eps_diss, courant, evolve_formulation, &
      amr_maxlevel, amr_blocksize
 use nr_api, only: nr_init, nr_regrid, nr_nblocks, nr_blocksize, nr_get_block, nr_get_block_metric, &
      nr_set_dust_source, nr_evolve_to, nr_get_metric, nr_constraints, nr_set_refine_sphere, nr_finalise
 use conformal_layout, only: ivar_chi, ivar_gxx, ivar_alpha
 use matter_source, only: set_tmunu_source, clear_tmunu_source
 use awa_initial_data, only: awa_init_gauge_wave
 use integrators, only: cfl_timestep_3d
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_amr_all

 private

 real(dp), parameter :: pi = 3.141592653589793_dp
 ! refined slab |x| < slab_half of the gauge-wave test
 real(dp) :: slab_half = 0.15_dp
 ! conserved density of the FLRW test and its initial Hubble rate
 real(dp), parameter :: hubble0 = 10.5535_dp, rhostar = 3._dp*hubble0**2/(8._dp*pi)

contains

!-----------------------------------------------------------------------
!+
!  Run the AMR tests
!+
!-----------------------------------------------------------------------
subroutine test_amr_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing adaptive mesh refinement'
 call test_amr_prolong(ntests, npass)
 call test_amr_curvature(ntests, npass)
 call test_amr_gauge_wave(ntests, npass)
 call test_amr_flrw(ntests, npass)
 call test_amr_api(ntests, npass)

end subroutine test_amr_all

!-----------------------------------------------------------------------
!+
!  Polynomial of degree 5 in each coordinate, and a smooth periodic field
!+
!-----------------------------------------------------------------------
pure real(dp) function poly(x)
 real(dp), intent(in) :: x(3)

 poly = (1._dp + x(1) - 3._dp*x(1)**5) * (2._dp + x(2) - x(2)**4) * (1._dp + x(3)**3 - x(3)**5)

end function poly

pure real(dp) function smooth(x)
 real(dp), intent(in) :: x(3)

 smooth = sin(2._dp*pi*x(1) + 0.3_dp) * cos(2._dp*pi*x(2)) * sin(4._dp*pi*x(3) + 1._dp)

end function smooth

!-----------------------------------------------------------------------
!+
!  Set the fields of every block (interior only) from poly and smooth
!+
!-----------------------------------------------------------------------
subroutine set_fields(g, offset)
 type(amr_grid), intent(inout) :: g
 real(dp), intent(in) :: offset
 integer :: id, i, j, k
 real(dp) :: x(3)

 do id = 0, g%nblk
    associate(b => g%blk(id))
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                call b%coord(i, j, k, x(1), x(2), x(3))
                b%u(i, j, k, 1) = poly(x) + offset
                b%u(i, j, k, 2) = smooth(x)
             enddo
          enddo
       enddo
    end associate
 enddo

end subroutine set_fields

!-----------------------------------------------------------------------
!+
!  Largest error of field ivar against its exact values on the refined
!  blocks, over the interior or over the ghost cells
!+
!-----------------------------------------------------------------------
real(dp) function block_error(g, ivar, ghosts) result(err)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: ivar
 logical, intent(in) :: ghosts
 integer :: id, i, j, k, ng
 real(dp) :: x(3), exact
 logical :: interior

 err = 0._dp
 ng = g%nghost
 do id = 1, g%nblk
    associate(b => g%blk(id))
       do k = 1-ng, b%nz+ng
          do j = 1-ng, b%ny+ng
             do i = 1-ng, b%nx+ng
                interior = (min(i, j, k) >= 1 .and. i <= b%nx .and. j <= b%ny .and. k <= b%nz)
                if (interior .eqv. ghosts) cycle
                call b%coord(i, j, k, x(1), x(2), x(3))
                if (ivar == 1) then
                   exact = poly(x)
                else
                   exact = smooth(x)
                endif
                err = max(err, abs(b%u(i, j, k, ivar) - exact))
             enddo
          enddo
       enddo
    end associate
 enddo

end function block_error

!-----------------------------------------------------------------------
!+
!  Regrid until the hierarchy no longer changes
!+
!-----------------------------------------------------------------------
subroutine regrid_to_convergence(g, niter)
 type(amr_grid), intent(inout) :: g
 integer, intent(out) :: niter
 logical :: changed

 changed = .true.
 niter = 0
 do while (changed .and. niter <= amr_maxlev)
    call amr_regrid(g, amr_tag_default, changed)
    niter = niter + 1
 enddo

end subroutine regrid_to_convergence

!-----------------------------------------------------------------------
!+
!  Nesting, prolongation and restriction on a static hierarchy
!+
!-----------------------------------------------------------------------
subroutine test_amr_prolong(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 integer :: ires, n, ierr, niter, nfail(1), nblocks(0:amr_maxlev), id
 real(dp) :: errg(2), errp, erri, errr
 logical :: changed

 call amr_clear_tags()
 call amr_set_sphere(1, [0.5_dp, 0.5_dp, 0.5_dp], 0.1_dp, 2)
 do ires = 1, 2
    n = 16 * 2**ires
    call amr_init(g, [n, n, n], [1._dp/n, 1._dp/n, 1._dp/n], [0._dp, 0._dp, 0._dp], &
         [bc_periodic, bc_periodic, bc_periodic], 2, 8, 2, 2, ierr)
    call set_fields(g, 0._dp)
    call g%blk(0)%fill_ghosts()
    call regrid_to_convergence(g, niter)
    call amr_block_ranges(g, nblocks)
    if (ires == 1) then
       write(*,'(3x,a,3(1x,i0),a,i0,a)') 'blocks per level:', nblocks(0:2), ' (', niter, ' regrids)'
       call checkval(g%nlev, 3, 0, nfail(1), 'amr levels from a refinement sphere')
       call update_test_scores(ntests, nfail, npass)
       call amr_regrid(g, amr_tag_default, changed)
       call checkval(changed, .false., nfail(1), 'amr regrid idempotent')
       call update_test_scores(ntests, nfail, npass)
       ! new blocks were prolongated from the polynomial: exact
       erri = block_error(g, 1, .false.)
       ! ghost cells (copies and prolongation) of the polynomial: exact
       call set_fields(g, 0._dp)
       call amr_fill_all(g)
       errp = block_error(g, 1, .true.)
       write(*,'(3x,a,2es10.2)') 'polynomial: error of prolongated blocks, ghosts =', erri, errp
       call checkval(erri, 0._dp, 8.e-15_dp, nfail(1), 'amr prolongation exact for degree 5')
       call update_test_scores(ntests, nfail, npass)
       call checkval(errp, 0._dp, 8.e-15_dp, nfail(1), 'amr ghost cells exact for degree 5')
       call update_test_scores(ntests, nfail, npass)
       ! restriction: injection of the fine values into the coincident coarse nodes
       call set_fields(g, 0._dp)
       do id = g%first(2), g%last(2)
          g%blk(id)%u(:,:,:,1) = g%blk(id)%u(:,:,:,1) + 1._dp
       enddo
       call amr_restrict(g, 2)
       errr = restrict_error(g)
       call checkval(errr, 0._dp, 1.e-16_dp, nfail(1), 'amr restriction is injection')
       call update_test_scores(ntests, nfail, npass)
    endif
    call set_fields(g, 0._dp)
    call amr_fill_all(g)
    errg(ires) = block_error(g, 2, .true.)
    call amr_destroy(g)
 enddo
 write(*,'(3x,a,2es10.2,a,f6.1)') 'smooth field: ghost error (32, 64) =', errg, ' ratio =', errg(1)/errg(2)
 call checkval(errg(1)/errg(2), 64._dp, 7.e-3_dp, nfail(1), 'amr prolongation 6th order')
 call update_test_scores(ntests, nfail, npass)
 call amr_clear_tags()

end subroutine test_amr_prolong

!-----------------------------------------------------------------------
!+
!  Error of the restriction test: level-1 nodes coincident with level-2
!  nodes hold poly + 1, the others poly
!+
!-----------------------------------------------------------------------
real(dp) function restrict_error(g) result(err)
 type(amr_grid), intent(in) :: g
 logical, allocatable :: mask(:,:,:)
 integer :: id, i, j, k
 real(dp) :: x(3), exact

 err = 0._dp
 do id = g%first(1), g%last(1)
    associate(b => g%blk(id))
       allocate(mask(b%nx, b%ny, b%nz))
       call amr_covered(g, id, mask)
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                call b%coord(i, j, k, x(1), x(2), x(3))
                exact = poly(x)
                if (.not. mask(i, j, k)) exact = exact + 1._dp
                err = max(err, abs(b%u(i, j, k, 1) - exact))
             enddo
          enddo
       enddo
       deallocate(mask)
    end associate
 enddo

end function restrict_error

!-----------------------------------------------------------------------
!+
!  Curvature criterion: a conformal factor chi = (1 + m/2r)^-4 (as for a
!  puncture) is refined towards its centre, to the deepest level allowed
!+
!-----------------------------------------------------------------------
subroutine test_amr_curvature(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 integer :: n, ierr, niter, nfail(1), nblocks(0:amr_maxlev), id, i, j, k
 real(dp) :: x(3), r, rmin, rmax

 call amr_clear_tags()
 tag_curv_tol = 0.05_dp
 ntag_vars = 1
 tag_vars(1) = 1
 n = 64
 call amr_init(g, [n, n, n], [0.25_dp, 0.25_dp, 0.25_dp], [-8._dp, -8._dp, -8._dp], &
      [bc_sommerfeld, bc_sommerfeld, bc_sommerfeld], 1, 8, 4, 2, ierr)
 call set_chi(g)
 call g%blk(0)%fill_ghosts()
 niter = 0
 call regrid_chi(g, niter)
 call amr_block_ranges(g, nblocks)
 ! the finest level must contain the centre
 rmin = huge(1._dp)
 rmax = 0._dp
 do id = g%first(g%nlev-1), g%last(g%nlev-1)
    do k = 1, g%nb
       do j = 1, g%nb
          do i = 1, g%nb
             call g%blk(id)%coord(i, j, k, x(1), x(2), x(3))
             r = sqrt(sum(x**2))
             rmin = min(rmin, r)
             rmax = max(rmax, r)
          enddo
       enddo
    enddo
 enddo
 write(*,'(3x,a,5(1x,i0),2(a,f6.2))') 'curvature tags, blocks per level:', nblocks(0:4), &
      '; finest level covers r =', rmin, ' to', rmax
 call checkval(g%nlev, 5, 0, nfail(1), 'amr curvature criterion refines to maxlevel')
 call update_test_scores(ntests, nfail, npass)
 call checkval(rmin < 1.8_dp*g%dx0(1)/16._dp, .true., nfail(1), 'amr finest level at the puncture')
 call update_test_scores(ntests, nfail, npass)
 call amr_destroy(g)
 call amr_clear_tags()

end subroutine test_amr_curvature

!-----------------------------------------------------------------------
!+
!  Regrid with the conformal factor reset to its exact values on all
!  levels after each regrid (so that the tags see the exact profile)
!+
!-----------------------------------------------------------------------
subroutine regrid_chi(g, niter)
 type(amr_grid), intent(inout) :: g
 integer, intent(inout) :: niter
 logical :: changed

 changed = .true.
 do while (changed .and. niter <= amr_maxlev)
    call amr_regrid(g, amr_tag_default, changed)
    call set_chi(g)
    call amr_fill_all(g)
    niter = niter + 1
 enddo

end subroutine regrid_chi

subroutine set_chi(g)
 type(amr_grid), intent(inout) :: g
 integer :: id, i, j, k
 real(dp) :: x(3), r

 do id = 0, g%nblk
    associate(b => g%blk(id))
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                call b%coord(i, j, k, x(1), x(2), x(3))
                r = sqrt(sum(x**2) + 1.e-4_dp)
                b%u(i, j, k, 1) = (1._dp + 0.5_dp/r)**(-4)
             enddo
          enddo
       enddo
    end associate
 enddo

end subroutine set_chi

!-----------------------------------------------------------------------
!+
!  Refine the slab |x| < slab_half to level 1
!+
!-----------------------------------------------------------------------
subroutine slab_tagger(g, l, c, id, off, refine)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l, c(3), id, off(3)
 logical, intent(out) :: refine
 real(dp) :: xlo, xhi, dx(3)

 dx = amr_dx(g, l)
 xlo = g%origin(1) + c(1)*g%nb*dx(1)
 xhi = xlo + (g%nb - 1)*dx(1)
 refine = (l == 0 .and. xhi > -slab_half .and. xlo < slab_half)

end subroutine slab_tagger

!-----------------------------------------------------------------------
!+
!  AwA gauge wave along x through a refined slab: L2 error in g_xx at
!  t = 1 (one crossing) with and without the slab, at two resolutions
!+
!-----------------------------------------------------------------------
subroutine test_amr_gauge_wave(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: err(2, 0:1), saved_eps, saved_f, saved_eta
 character(len=32) :: saved_lapse
 integer :: ires, lmax, ierr, nfail(1)

 saved_lapse = lapse_gauge
 saved_f = harmonic_f
 saved_eta = bssn_eta
 saved_eps = eps_diss
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp
 bssn_eta = 0._dp
 eps_diss = 0.1_dp
 call set_formulation('bssn', ierr)
 do ires = 1, 2
    do lmax = 0, 1
       call gauge_wave_amr(16*2**ires, lmax, err(ires, lmax))
    enddo
    write(*,'(3x,a,i0,a,2es11.3)') 'gauge wave nx = ', 16*2**ires, ': L2 error uniform, refined slab =', &
         err(ires, :)
 enddo
 write(*,'(3x,a,2f7.2)') 'convergence ratios (uniform, refined) =', err(1, :)/err(2, :)
 call checkval(err(2, 1) < err(2, 0), .true., nfail(1), 'amr gauge wave refined error below uniform')
 call update_test_scores(ntests, nfail, npass)
 call checkval(err(1, 1)/err(2, 1), 16._dp, 6.e-2_dp, nfail(1), 'amr gauge wave 4th order')
 call update_test_scores(ntests, nfail, npass)
 lapse_gauge = saved_lapse
 harmonic_f = saved_f
 bssn_eta = saved_eta
 eps_diss = saved_eps

end subroutine test_amr_gauge_wave

!-----------------------------------------------------------------------
!+
!  One gauge-wave run on an (nx, 8, 8) root grid with lmax levels
!+
!-----------------------------------------------------------------------
subroutine gauge_wave_amr(nx, lmax, err)
 integer, intent(in) :: nx, lmax
 real(dp), intent(out) :: err
 real(dp), parameter :: amp = 0.01_dp, t_final = 1._dp
 type(amr_grid) :: g
 real(dp) :: dx, t, dt
 integer :: ierr, id
 logical :: changed

 dx = 1._dp / nx
 call amr_init(g, [nx, 8, 8], [dx, dx, dx], [-0.5_dp, 0._dp, 0._dp], &
      [bc_periodic, bc_periodic, bc_periodic], evolve_nvars(), 8, lmax, 2, ierr)
 call amr_regrid(g, slab_tagger, changed)
 do id = 0, g%nblk
    call awa_init_gauge_wave(g%blk(id), g%blk(id)%u, 'bssn', t=0._dp, amplitude=amp, kx=2._dp*pi)
 enddo
 call amr_fill_all(g)
 t = 0._dp
 dt = cfl_timestep_3d(1._dp, dx, dx, dx, courant)
 do while (t < t_final - 1.e-12_dp)
    dt = min(dt, t_final - t)
    call amr_advance(g, dt, vacuum_rhs)
    t = t + dt
 enddo
 err = gxx_error(g, t, amp)
 call amr_destroy(g)

end subroutine gauge_wave_amr

subroutine vacuum_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)

 call evolve_rhs(mesh, t, u, dudt)

end subroutine vacuum_rhs

!-----------------------------------------------------------------------
!+
!  Volume-weighted L2 error of g_xx = gt_xx/chi against the gauge wave,
!  over the nodes of each level not covered by a finer level
!+
!-----------------------------------------------------------------------
real(dp) function gxx_error(g, t, amp) result(err)
 type(amr_grid), intent(in) :: g
 real(dp), intent(in) :: t, amp
 logical, allocatable :: mask(:,:,:)
 real(dp) :: x(3), gxx, vol, sumsq, sumvol
 integer :: id, i, j, k

 sumsq = 0._dp
 sumvol = 0._dp
 do id = 0, g%nblk
    associate(b => g%blk(id))
       allocate(mask(b%nx, b%ny, b%nz))
       call amr_covered(g, id, mask)
       vol = b%dx * b%dy * b%dz
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                if (.not. mask(i, j, k)) cycle
                call b%coord(i, j, k, x(1), x(2), x(3))
                gxx = b%u(i, j, k, ivar_gxx) / b%u(i, j, k, ivar_chi)
                sumsq = sumsq + vol * (gxx - 1._dp - amp*sin(2._dp*pi*(x(1) - t)))**2
                sumvol = sumvol + vol
             enddo
          enddo
       enddo
       deallocate(mask)
    end associate
 enddo
 err = sqrt(sumsq / sumvol)

end function gxx_error

!-----------------------------------------------------------------------
!+
!  Dust FLRW (harmonic slicing f = 1/3, zero shift) from a = 1 to 4 with a
!  sphere refined to level 2. Each level follows a(eta) = (2 pi/3) rho* eta^2
!  with its own time-step error, so a differs between levels by an amount
!  that must converge at 4th order with the time step
!+
!-----------------------------------------------------------------------
subroutine test_amr_flrw(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp) :: saved_f, saved_eps, spread(2), err(2)
 character(len=32) :: saved_lapse
 integer :: ierr, ires, nfail(1)

 saved_lapse = lapse_gauge
 saved_f = harmonic_f
 saved_eps = eps_diss
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp/3._dp
 eps_diss = 0.1_dp
 call set_formulation('bssn', ierr)
 call amr_clear_tags()
 call amr_set_sphere(1, [0.5_dp, 0.5_dp, 0.5_dp], 0.1_dp, 2)
 do ires = 1, 2
    call flrw_amr_run(0.5_dp**ires, spread(ires), err(ires))
    write(*,'(3x,a,f5.2,a,es10.2,a,es10.2)') 'dust FLRW, dt/dt_cfl = ', 0.5_dp**ires, &
         ': spread in a over levels = ', spread(ires), ', max error in a = ', err(ires)
 enddo
 write(*,'(3x,a,f6.2)') 'ratio of the spreads =', spread(1)/spread(2)
 call checkval(err(2), 0._dp, 6.5e-8_dp, nfail(1), 'amr flrw scale factor')
 call update_test_scores(ntests, nfail, npass)
 call checkval(spread(1)/spread(2), 16._dp, 2.5e-2_dp, nfail(1), 'amr flrw spread over levels 4th order')
 call update_test_scores(ntests, nfail, npass)
 call clear_tmunu_source()
 call amr_clear_tags()
 lapse_gauge = saved_lapse
 harmonic_f = saved_f
 eps_diss = saved_eps

end subroutine test_amr_flrw

!-----------------------------------------------------------------------
!+
!  One FLRW run with root time step cfac times the Courant limit,
!  returning the relative spread of a over all nodes of all levels and
!  the largest relative error in a
!+
!-----------------------------------------------------------------------
subroutine flrw_amr_run(cfac, spread, err)
 real(dp), intent(in) :: cfac
 real(dp), intent(out) :: spread, err
 type(amr_grid) :: g
 real(dp), allocatable :: alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), u(:,:,:,:)
 real(dp) :: t, dt, t_final, dx, amin, amax, aex
 integer :: ierr, id, n, d, niter

 n = 16
 dx = 1._dp / n
 call amr_init(g, [n, n, n], [dx, dx, dx], [0._dp, 0._dp, 0._dp], &
      [bc_periodic, bc_periodic, bc_periodic], evolve_nvars(), 8, 2, 2, ierr)
 call regrid_to_convergence(g, niter)
 ! a = 1, alpha = 1, beta = 0, gamma_ij = delta_ij, K_ij = -H0 delta_ij on every block
 do id = 0, g%nblk
    associate(b => g%blk(id))
       allocate(alpha(b%nx, b%ny, b%nz), beta(3, b%nx, b%ny, b%nz), g3(3, 3, b%nx, b%ny, b%nz), &
                kij(3, 3, b%nx, b%ny, b%nz))
       alpha = 1._dp
       beta = 0._dp
       g3 = 0._dp
       kij = 0._dp
       do d = 1, 3
          g3(d, d, :, :, :) = 1._dp
          kij(d, d, :, :, :) = -hubble0
       enddo
       allocate(u, source=b%u)
       call evolve_from_adm(b, 0._dp, alpha, beta, g3, u, kij)
       b%u = u
       deallocate(alpha, beta, g3, kij, u)
    end associate
 enddo
 call init_connection(g)
 t = 2._dp / hubble0
 g%t = t
 t_final = 2._dp * t
 dt = cfac * cfl_timestep_3d(1._dp, dx, dx, dx, courant)
 do while (t < t_final - 1.e-12_dp)
    dt = min(dt, t_final - t)
    call amr_advance(g, dt, dust_rhs)
    t = t + dt
 enddo
 ! a = chi^(-1/2) on all nodes of all levels
 amin = huge(1._dp)
 amax = 0._dp
 do id = 0, g%nblk
    associate(b => g%blk(id))
       amin = min(amin, maxval(b%u(1:b%nx, 1:b%ny, 1:b%nz, ivar_chi))**(-0.5_dp))
       amax = max(amax, minval(b%u(1:b%nx, 1:b%ny, 1:b%nz, ivar_chi))**(-0.5_dp))
    end associate
 enddo
 aex = (2._dp*pi/3._dp) * rhostar * t**2
 spread = (amax - amin) / aex
 err = max(abs(amax - aex), abs(amin - aex)) / aex
 call amr_destroy(g)

end subroutine flrw_amr_run

!-----------------------------------------------------------------------
!+
!  Fill the ghost cells of the hierarchy and recompute the connection
!  functions of every block from them
!+
!-----------------------------------------------------------------------
subroutine init_connection(g)
 type(amr_grid), intent(inout) :: g
 real(dp), allocatable :: u(:,:,:,:)
 integer :: id

 call amr_fill_all(g)
 do id = 0, g%nblk
    allocate(u, source=g%blk(id)%u)
    call evolve_connection(g%blk(id), u)
    g%blk(id)%u = u
    deallocate(u)
 enddo
 call amr_fill_all(g)

end subroutine init_connection

!-----------------------------------------------------------------------
!+
!  RHS with the source of dust at rest, T_00 = alpha^2 rho*/sqrt(gamma),
!  sqrt(gamma) = chi^(-3/2)
!+
!-----------------------------------------------------------------------
subroutine dust_rhs(mesh, t, u, dudt)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), allocatable :: tmunu(:,:,:,:,:)

 allocate(tmunu(0:3, 0:3, mesh%nx, mesh%ny, mesh%nz))
 tmunu = 0._dp
 tmunu(0, 0, :, :, :) = u(1:mesh%nx, 1:mesh%ny, 1:mesh%nz, ivar_alpha)**2 * rhostar &
                        * u(1:mesh%nx, 1:mesh%ny, 1:mesh%nz, ivar_chi)**1.5_dp
 call set_tmunu_source(tmunu)
 call evolve_rhs(mesh, t, u, dudt)

end subroutine dust_rhs

!-----------------------------------------------------------------------
!+
!  Dust FLRW through nr_api with one refined level: regrid from a sphere,
!  the dust source set on the root and on every block, and the metric of
!  the blocks read back. The levels differ only by their time-step errors
!  (4th order in dt), which set the small gradients of the block metric
!+
!-----------------------------------------------------------------------
subroutine test_amr_api(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 real(dp) :: alpha(n, n, n), beta(3, n, n, n), g3(3, 3, n, n, n), kij(3, 3, n, n, n)
 real(dp) :: gcov(0:3, 0:3, n, n, n), gcon(0:3, 0:3, n, n, n), sqrtg(n, n, n), dgcov(0:3, 0:3, 3, n, n, n)
 real(dp), allocatable :: bgcov(:,:,:,:,:), bgcon(:,:,:,:,:), bsqrtg(:,:,:), bdg(:,:,:,:,:,:)
 real(dp) :: saved_f, saved_eps, saved_courant, t0, t1, aex, err_root, err_blk, dmax, cnorm, hnorm
 character(len=32) :: saved_lapse, saved_form
 integer :: ierr, i, nfail(1), nb, level, parent, child(8)
 real(dp) :: origin(3), dxb(3)
 logical :: changed

 saved_lapse = lapse_gauge
 saved_f = harmonic_f
 saved_eps = eps_diss
 saved_form = evolve_formulation
 lapse_gauge = 'harmonic'
 harmonic_f = 1._dp/3._dp
 eps_diss = 0.1_dp
 saved_courant = courant
 evolve_formulation = 'bssn'
 courant = 0.05_dp
 amr_maxlevel = 1
 amr_blocksize = 8
 alpha = 1._dp
 beta = 0._dp
 g3 = 0._dp
 kij = 0._dp
 do i = 1, 3
    g3(i, i, :, :, :) = 1._dp
    kij(i, i, :, :, :) = -hubble0
 enddo
 t0 = 2._dp / hubble0
 t1 = 2._dp * t0
 call nr_init([n, n, n], [0._dp, 0._dp, 0._dp], [1._dp/n, 1._dp/n, 1._dp/n], t0, alpha, beta, g3, kij, &
      no_tmunu, ierr)
 ! a sphere inside one root block: 8 blocks
 call nr_set_refine_sphere(1, [0.25_dp, 0.25_dp, 0.25_dp], 0.1_dp, 1)
 call nr_regrid(changed)
 call checkval(nr_nblocks(), 8, 0, nfail(1), 'amr api blocks from a sphere')
 call update_test_scores(ntests, nfail, npass)
 nb = nr_blocksize()
 call set_uniform_dust(n, t0, t1, 0)
 do i = 1, nr_nblocks()
    call set_uniform_dust(nb, t0, t1, i)
 enddo
 call nr_evolve_to(t1)
 aex = (2._dp*pi/3._dp) * rhostar * t1**2
 call nr_get_metric(gcov, gcon, sqrtg, dgcov)
 err_root = maxval(abs(sqrt(gcov(1, 1, :, :, :)) - aex)) / aex
 allocate(bgcov(0:3, 0:3, nb+2, nb+2, nb+2), bgcon(0:3, 0:3, nb+2, nb+2, nb+2), bsqrtg(nb+2, nb+2, nb+2), &
          bdg(0:3, 0:3, 3, nb+2, nb+2, nb+2))
 err_blk = 0._dp
 dmax = 0._dp
 do i = 1, nr_nblocks()
    call nr_get_block(i, level, origin, dxb, parent, child)
    call nr_get_block_metric(i, bgcov, bgcon, bsqrtg, bdg)
    err_blk = max(err_blk, maxval(abs(sqrt(bgcov(1, 1, :, :, :)) - aex)) / aex)
    dmax = max(dmax, maxval(abs(bdg)) / aex**2)
 enddo
 call nr_constraints(cnorm, hnorm)
 write(*,'(3x,a,3es10.2,a,es10.2)') 'nr_api dust FLRW, error in a on root, blocks; |d g|/a^2 =', &
      err_root, err_blk, dmax, '; <|H|>/16 pi rho =', hnorm / (16._dp*pi*rhostar/aex**3)
 call checkval(err_root, 0._dp, 2.5e-7_dp, nfail(1), 'amr api scale factor on root')
 call update_test_scores(ntests, nfail, npass)
 call checkval(err_blk, 0._dp, 2.e-7_dp, nfail(1), 'amr api scale factor on blocks')
 call update_test_scores(ntests, nfail, npass)
 call checkval(dmax, 0._dp, 1.e-5_dp, nfail(1), 'amr api block metric uniform')
 call update_test_scores(ntests, nfail, npass)
 call checkval(hnorm / (16._dp*pi*rhostar/aex**3), 0._dp, 3.5e-7_dp, nfail(1), 'amr api constraints')
 call update_test_scores(ntests, nfail, npass)
 call nr_finalise()
 amr_maxlevel = 0
 amr_blocksize = 16
 lapse_gauge = saved_lapse
 harmonic_f = saved_f
 eps_diss = saved_eps
 evolve_formulation = saved_form
 courant = saved_courant

end subroutine test_amr_api

!-----------------------------------------------------------------------
!+
!  Uniform dust at rest on m^3 nodes of block id (0 = root grid)
!+
!-----------------------------------------------------------------------
subroutine set_uniform_dust(m, t0, t1, id)
 integer, intent(in) :: m, id
 real(dp), intent(in) :: t0, t1
 real(dp), allocatable :: dens(:,:,:), mom(:,:,:,:)

 allocate(dens(m, m, m), mom(3, m, m, m))
 dens = rhostar
 mom = 0._dp
 call nr_set_dust_source(t0, dens, mom, t1, dens, mom, id)

end subroutine set_uniform_dust

!-----------------------------------------------------------------------
!+
!  Host T_munu that is never used (the dust source replaces it)
!+
!-----------------------------------------------------------------------
subroutine no_tmunu(t, gcov, metricderivs, tmunu)
 real(dp), intent(in) :: t, gcov(0:, 0:, :, :, :), metricderivs(0:, 0:, :, :, :, :)
 real(dp), intent(out) :: tmunu(0:, 0:, :, :, :)

 tmunu = 0._dp

end subroutine no_tmunu

end module test_amr
