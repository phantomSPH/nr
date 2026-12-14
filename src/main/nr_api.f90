!--------------------------------------------------------------------------!
! NR code — public interface for a host code (e.g. Phantom)
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module nr_api
!
! The interface through which a host code drives the NR evolution of the
! metric on a periodic, vertex-centred Cartesian grid: node (i,j,k) is at
! origin + (i-1,j-1,k-1)*dx for i = 1..n, and node n+1 is node 1. This is
! the layout of Phantom's metric_et_utils grid.
!
! The host supplies the initial ADM data and a routine that returns the
! covariant stress-energy tensor T_munu at the grid nodes for a given
! 4-metric on the grid. nr_evolve_to calls it at every Runge-Kutta stage, so
! the matter source is consistent with the metric at each stage.
!
! All grid arrays have the shapes of spacetime_grid: gcov(0:3,0:3,nx,ny,nz)
! and metricderivs(0:3,0:3,3,nx,ny,nz) (spatial derivatives d_i g_munu).
!
! With amr_maxlevel > 0 the grid is the root of a hierarchy of refined
! blocks (amr_hierarchy) of nb^3 nodes, created by nr_regrid from the
! refinement criteria of amr_tagging and from points given by the host
! (e.g. particles whose smoothing lengths need a finer grid). The matter
! on the blocks must then be dust, set block by block with
! nr_set_dust_source; the host reads the metric of each block with
! nr_get_block_metric, on (nb+2)^3 nodes from one node below the block's
! first node to one node beyond its last, so that every point of the
! block's region can be interpolated from it.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: those of nr_options
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, amr_hierarchy, amr_tagging, nr_evolve,
!                nr_options, conformal_layout, matter_source, spacetime_grid, puncture_data,
!                evolve_conformal, gw_extract, infile_utils, omp_lib, fd_operators
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_outgoing, bc_radiative
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init
 use amr_hierarchy, only: amr_grid, amr_block, amr_init, amr_destroy, amr_advance, amr_regrid, &
      amr_covered, amr_find, amr_dx, amr_timers, itime_rhs, itime_fill, itime_restrict, itime_post
 use omp_lib, only: omp_get_wtime
 use fd_operators, only: fd_active_order
 use amr_tagging, only: amr_tag_default, amr_clear_tags, tag_curv_tol, ntag_vars, tag_vars, amr_set_sphere
 use nr_evolve, only: evolve_nvars, evolve_rhs, evolve_constraints, evolve_from_adm, &
      evolve_export_spacetime_grid, evolve_apply_options, get_formulation_name, evolve_max_expansion, &
      iformulation, iform_ghg, iform_dummy, evolve_var_label
 use nr_options, only: write_options_evolve, read_options_evolve, courant, courant_expansion, fd_order, &
      lapse_gauge_id, lapse_id_1pluslog, amr_maxlevel, amr_blocksize, amr_curv_tol, outer_bc, &
      punc_radius, wave_radius, wave_level, enforce_algebraic, punc_id_nh
 use conformal_layout, only: ivar_chi, ivar_alpha, ivar_betax, ivar_betaz, ivar_gxx, ivar_K, ivar_Axx
 use matter_source, only: set_tmunu_source, clear_tmunu_source, tmunu_func, dust_tmunu, set_block_source
 use spacetime_grid, only: spacetime_grid_type
 use puncture_data, only: puncture_solve, puncture_adm_at, max_punc
 use evolve_conformal, only: conformal_puncture_state, conformal_enforce_algebraic
 use gw_extract, only: gw_box, gw_nfield, gw_psi4_box, gw_adm_box, gw_weyl_node
 use amr_dump, only: amr_dump_write, amr_dump_open, amr_dump_grid, amr_dump_read, amr_fields
 use dump_utils, only: dump_h, maxphead, allocate_header, free_header, add_to_iheader, add_to_rheader, extract
 use infile_utils, only: inopts
 implicit none

 !--real kind of all arrays passed through this interface
 integer, parameter, public :: nr_dp = dp

 !--routine of the host returning T_munu on the grid nodes for a given metric
 public :: tmunu_func
 public :: nr_linked, nr_init, nr_evolve_to, nr_get_metric, nr_time, nr_constraints
 public :: nr_formulation, nr_finalise, nr_dt_expansion, nr_solve_constraints
 public :: nr_set_dust_source
 public :: nr_regrid, nr_nblocks, nr_blocksize, nr_get_block, nr_get_block_metric, nr_set_refine_sphere
 public :: nr_maxlevel, nr_find_block
 public :: nr_write_options, nr_read_options
 public :: nr_init_punctures, nr_npunctures, nr_puncture_position, nr_interp
 public :: nr_psi4, nr_adm_integrands, nr_adm_at
 public :: nr_timers, ntime_nr
 public :: nr_write_dump, nr_restart_from_dump

 private

 !--coordinate densities of dust on one block at the two times of tdust
 type :: dust_t
  real(dp), allocatable :: d(:,:,:,:), p(:,:,:,:,:)
 end type dust_t

 type(amr_grid) :: hier
 real(dp), allocatable :: tmunu(:,:,:,:,:)
 type(spacetime_grid_type) :: grid
 procedure(tmunu_func), pointer :: host_tmunu => null()
 ! dust source: coordinate densities D and D u_i at times t0 and t1 on each
 ! block (0 = the root grid), between which the evolution interpolates
 ! linearly (instead of calling the host)
 logical :: use_dust = .false.
 real(dp) :: tdust(2) = 0._dp
 type(dust_t), allocatable :: dust(:)
 ! vacuum spacetime (no matter source on any block)
 logical :: vacuum = .false.
 ! moving punctures, followed by the refinement: positions and the shift
 ! there at the end of the last step, and their masses
 integer :: npunc = 0
 real(dp) :: xpunc(3, max_punc) = 0._dp, bpunc(3, max_punc) = 0._dp, mpunc(max_punc) = 0._dp
 ! smoothing length of the grid nodes in dumps, in units of their spacing:
 ! as for splash's grid formats (e.g. FITS), h = dx, with which the cubic
 ! spline kernel is the cubic B-spline of the grid and the weights m/(rho h^3)
 ! of the nodes are 1, so splash interpolates the fields exactly at the nodes
 ! and sums to 1 between them
 real(dp), parameter :: hfact_dump = 1._dp
 ! fields for visualisation in the dumps (see block_vis_fields)
 integer, parameter :: nvis = 11
 character(len=*), parameter :: vis_labels(nvis) = [character(len=11) :: 'vx', 'vy', 'vz', &
      'rpsi4_re', 'rpsi4_im', 'EijEij', 'BijBij', 'EijBij', 'kretschmann', 'H', '|M|']
 ! accumulated wall-clock time (s) of nr_evolve_to and of regridding
 real(dp) :: time_evolve = 0._dp, time_regrid = 0._dp
 ! number of timers returned by nr_timers
 integer, parameter :: ntime_nr = 6

contains

!----------------------------------------------------------------
!+
!  The NR library is linked (a stub of this module returns .false.)
!+
!----------------------------------------------------------------
logical function nr_linked()

 nr_linked = .true.

end function nr_linked

!----------------------------------------------------------------
!+
!  Set up the grid and the initial data from ADM variables at the
!  nodes: lapse alpha(nx,ny,nz), shift beta(3,nx,ny,nz), spatial metric
!  g3(3,3,nx,ny,nz) and extrinsic curvature kij(3,3,nx,ny,nz)
!+
!----------------------------------------------------------------
subroutine nr_init(n, origin, dx, t0, alpha, beta, g3, kij, get_tmunu, ierr)
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: origin(3), dx(3), t0
 real(dp), intent(in) :: alpha(:,:,:), beta(:,:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:)
 procedure(tmunu_func) :: get_tmunu
 integer, intent(out) :: ierr
 real(dp), allocatable :: u(:,:,:,:)

 call init_hierarchy(n, origin, dx, t0, ierr)
 if (ierr /= 0) return
 allocate(u, source=hier%blk(0)%u)
 call evolve_from_adm(hier%blk(0), t0, alpha, beta, g3, u, kij)
 hier%blk(0)%u = u
 call hier%blk(0)%fill_ghosts()
 allocate(tmunu(0:3, 0:3, n(1), n(2), n(3)))
 allocate(dust(0:0))
 host_tmunu => get_tmunu
 call set_refinement_criteria()
 call evolve_export_spacetime_grid(hier%blk(0), t0, hier%blk(0)%u, grid)

end subroutine nr_init

!----------------------------------------------------------------
!+
!  Apply the options and set up the root grid of n nodes from origin
!  with spacing dx and the outer boundary condition of the options
!+
!----------------------------------------------------------------
subroutine init_hierarchy(n, origin, dx, t0, ierr)
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: origin(3), dx(3), t0
 integer, intent(out) :: ierr
 integer :: bc

 call evolve_apply_options(ierr)
 if (ierr /= 0) return
 call nr_finalise()
 select case (trim(adjustl(outer_bc)))
 case ('radiative')
    bc = bc_radiative
 case ('periodic')
    bc = bc_periodic
 case default
    write(*,'(a,a,a)') ' ERROR: unknown outer_bc "', trim(outer_bc), '"'
    ierr = 1
    return
 end select
 ! ghost layers for the centred, lopsided and dissipation stencils
 call amr_init(hier, n, dx, origin, [bc, bc, bc], evolve_nvars(), amr_blocksize, amr_maxlevel, 2, ierr, &
               nghost=fd_active_order()/2 + 1)
 if (ierr /= 0) return
 hier%t = t0

end subroutine init_hierarchy

!----------------------------------------------------------------
!+
!  Set up the grid with Bowen-York puncture data in vacuum for np black
!  holes at positions x(3,np) with momenta p(3,np) and spins s(3,np),
!  each of mass madm(np) (see puncture_data), with the pre-collapsed
!  lapse and zero shift. The root grid has n nodes from origin with
!  spacing dx (which should not put a puncture on a node), and is refined
!  about each puncture down to amr_maxlevel (radius punc_radius at the
!  finest level, doubling per level) and, optionally, about the origin
!  down to wave_level (radius wave_radius) to resolve the waves. The
!  punctures are then tracked, and the refinement follows them
!+
!----------------------------------------------------------------
subroutine nr_init_punctures(n, origin, dx, t0, np, x, p, s, madm, ierr)
 integer, intent(in) :: n(3), np
 real(dp), intent(in) :: origin(3), dx(3), t0, x(3, np), p(3, np), s(3, np), madm(np)
 integer, intent(out) :: ierr
 real(dp) :: wfine, mtot
 integer :: nbox, l
 logical :: changed

 call init_hierarchy(n, origin, dx, t0, ierr)
 if (ierr /= 0) return
 if (iformulation == iform_ghg .or. np > max_punc) then
    write(*,'(a)') ' ERROR: puncture data need a conformal formulation and at most max_punc punctures'
    ierr = 2
    return
 endif

 ! nested boxes of the elliptic solver from just beyond the punctures to
 ! about 1000 times the total mass
 mtot = sum(madm)
 wfine = 1.25_dp*maxval(abs(x)) + 2._dp*mtot
 nbox = max(ceiling(log(1000._dp*mtot/wfine)/log(2._dp)) + 1, 2)
 call puncture_solve(np, x, p, s, madm, wfine, punc_id_nh, nbox, 1.e-8_dp, ierr, verbose=.true.)
 if (ierr /= 0) return

 vacuum = .true.
 call clear_tmunu_source()
 allocate(dust(0:0))
 npunc = np
 xpunc(:, 1:np) = x
 bpunc = 0._dp
 mpunc(1:np) = madm
 call amr_clear_tags()
 call set_refine_spheres()
 do l = 1, hier%maxlevel
    call nr_regrid(changed)
    if (.not. changed) exit
 enddo
 call set_state_pointwise(puncture_state)
 call evolve_export_spacetime_grid(hier%blk(0), t0, hier%blk(0)%u, grid)
 write(*,'(a,i0,a,i0,a)') ' nr_init_punctures: ', hier%nblk, ' refined blocks on ', hier%nlev, ' levels'
 write(*,'(a,20(1x,i0))') ' blocks per level:', (hier%last(l) - hier%first(l) + 1, l = 1, hier%nlev - 1)

end subroutine nr_init_punctures

!----------------------------------------------------------------
!+
!  Conformal state of the puncture data at a point
!+
!----------------------------------------------------------------
subroutine puncture_state(x, u)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: u(:)
 real(dp) :: psi, aij(3, 3)

 call puncture_adm_at(x, psi, aij)
 u = conformal_puncture_state(psi, aij, size(u))

end subroutine puncture_state

!----------------------------------------------------------------
!+
!  Set the state at every node of every block, ghost nodes included,
!  from a routine giving it at a point
!+
!----------------------------------------------------------------
subroutine set_state_pointwise(state_at)
 interface
  subroutine state_at(x, u)
   import dp
   real(dp), intent(in) :: x(3)
   real(dp), intent(out) :: u(:)
  end subroutine state_at
 end interface
 integer :: id, i, j, k, ng
 real(dp) :: x(3)

 do id = 0, hier%nblk
    associate(b => hier%blk(id))
       ng = b%nghost
       !$omp parallel do default(shared) collapse(2) private(i, j, k, x)
       do k = 1-ng, b%nz+ng
          do j = 1-ng, b%ny+ng
             do i = 1-ng, b%nx+ng
                call b%coord(i, j, k, x(1), x(2), x(3))
                call state_at(x, b%u(i, j, k, :))
             enddo
          enddo
       enddo
       !$omp end parallel do
    end associate
 enddo

end subroutine set_state_pointwise

!----------------------------------------------------------------
!+
!  Refinement spheres about the punctures and the wave zone
!+
!----------------------------------------------------------------
subroutine set_refine_spheres()
 integer :: i

 do i = 1, npunc
    call amr_set_sphere(i, xpunc(:, i), punc_radius, hier%maxlevel, grow=2._dp)
 enddo
 if (wave_radius > 0._dp .and. wave_level > 0) &
    call amr_set_sphere(npunc + 1, [0._dp, 0._dp, 0._dp], wave_radius, wave_level)

end subroutine set_refine_spheres

!----------------------------------------------------------------
!+
!  Move the punctures with the shift, dx/dt = -beta(x), over the last
!  step dt (second-order predictor-corrector with the shift at the start
!  and the end of the step), and move the refinement with them
!+
!----------------------------------------------------------------
subroutine track_punctures(dt)
 real(dp), intent(in) :: dt
 real(dp) :: xpred(3), bnew(3)
 integer :: i
 logical :: changed

 do i = 1, npunc
    xpred = xpunc(:, i) - dt*bpunc(:, i)
    bnew = shift_at(xpred)
    xpunc(:, i) = xpunc(:, i) - 0.5_dp*dt*(bpunc(:, i) + bnew)
    bpunc(:, i) = shift_at(xpunc(:, i))
 enddo
 call set_refine_spheres()
 call nr_regrid(changed)

end subroutine track_punctures

!----------------------------------------------------------------
!+
!  Shift vector at a point
!+
!----------------------------------------------------------------
function shift_at(x) result(beta)
 real(dp), intent(in) :: x(3)
 real(dp) :: beta(3)
 integer :: d

 do d = 1, 3
    beta(d) = nr_interp(x, ivar_betax + d - 1)
 enddo

end function shift_at

!----------------------------------------------------------------
!+
!  Number of tracked punctures and the position of puncture i
!+
!----------------------------------------------------------------
integer function nr_npunctures()

 nr_npunctures = npunc

end function nr_npunctures

function nr_puncture_position(i) result(x)
 integer, intent(in) :: i
 real(dp) :: x(3)

 x = xpunc(:, i)

end function nr_puncture_position

!----------------------------------------------------------------
!+
!  The finest block holding the point x (0 = root, -1 = outside the
!  grid) and the local index i0 of the first node of the 4-point
!  stencil about x in each direction, with s the position of x in units
!  of the node spacing from node i0 + 1
!+
!----------------------------------------------------------------
subroutine locate(x, id, i0, s)
 real(dp), intent(in) :: x(3)
 integer, intent(out) :: id, i0(3)
 real(dp), intent(out) :: s(3)
 real(dp) :: dxl(3), xl(3)
 integer :: l, c(3)

 id = -1
 do l = hier%nlev - 1, 1, -1
    dxl = amr_dx(hier, l)
    c = floor((x - hier%origin)/(hier%nb*dxl))
    id = amr_find(hier, l, c)
    if (id > 0) exit
 enddo
 if (id <= 0) then
    id = 0
    xl = (x - hier%origin)/hier%dx0
    if (any(xl < 0._dp .or. xl > hier%n0 - 1)) then
       id = -1
       return
    endif
 endif
 associate(b => hier%blk(id))
    xl = (x - [b%x0, b%y0, b%z0])/[b%dx, b%dy, b%dz] + 1._dp
    ! the stencil i0..i0+3 brackets x, and its derivatives fit in the ghosts
    i0 = min(max(floor(xl) - 1, 0), [b%nx, b%ny, b%nz] - 2)
    s = xl - i0 - 1._dp
 end associate

end subroutine locate

!----------------------------------------------------------------
!+
!  Variable iv of the state at the point x, by cubic interpolation on
!  the finest block holding it (0 outside the grid)
!+
!----------------------------------------------------------------
real(dp) function nr_interp(x, iv) result(val)
 real(dp), intent(in) :: x(3)
 integer, intent(in) :: iv
 real(dp) :: s(3), wx(4), wy(4), wz(4)
 integer :: id, i0(3), i, j, k

 val = 0._dp
 call locate(x, id, i0, s)
 if (id < 0) return
 wx = lagrange_weights(s(1))
 wy = lagrange_weights(s(2))
 wz = lagrange_weights(s(3))
 do k = 1, 4
    do j = 1, 4
       do i = 1, 4
          val = val + wx(i)*wy(j)*wz(k)*hier%blk(id)%u(i0(1)+i-1, i0(2)+j-1, i0(3)+k-1, iv)
       enddo
    enddo
 enddo

end function nr_interp

!----------------------------------------------------------------
!+
!  Weights of 4-point Lagrange interpolation at s from nodes -1, 0, 1, 2
!+
!----------------------------------------------------------------
pure function lagrange_weights(s) result(w)
 real(dp), intent(in) :: s
 real(dp) :: w(4)

 w(1) = -s*(s - 1._dp)*(s - 2._dp)/6._dp
 w(2) = (s + 1._dp)*(s - 1._dp)*(s - 2._dp)/2._dp
 w(3) = -(s + 1._dp)*s*(s - 2._dp)/2._dp
 w(4) = (s + 1._dp)*s*(s - 1._dp)/6._dp

end function lagrange_weights

!----------------------------------------------------------------
!+
!  Lapse, shift and spatial metric at the point x (conformal
!  formulations), by cubic interpolation of the evolved variables
!+
!----------------------------------------------------------------
subroutine nr_adm_at(x, alpha, beta, g3)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: alpha, beta(3), g3(3, 3)
 real(dp) :: chi, gt(6)
 integer :: c

 chi = max(nr_interp(x, ivar_chi), tiny(chi))
 alpha = nr_interp(x, ivar_alpha)
 beta = shift_at(x)
 do c = 1, 6
    gt(c) = nr_interp(x, ivar_gxx + c - 1)
 enddo
 g3 = reshape([gt(1), gt(2), gt(3), gt(2), gt(4), gt(5), gt(3), gt(5), gt(6)], [3, 3])/chi

end subroutine nr_adm_at

!----------------------------------------------------------------
!+
!  Box of 8^3 nodes of gamma_ij and K_ij (conformal formulations) about
!  the point x on the finest block holding it, for gw_extract: f, the
!  position xb of its first node and the node spacing h (ierr /= 0 if x
!  is outside the grid)
!+
!----------------------------------------------------------------
subroutine adm_box(x, f, xb, h, ierr)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: f(gw_box, gw_box, gw_box, gw_nfield), xb(3), h
 integer, intent(out) :: ierr
 real(dp) :: s(3)
 integer :: id, i0(3), lo(3)

 ierr = 1
 call locate(x, id, i0, s)
 if (id < 0) return
 ierr = 0
 associate(b => hier%blk(id))
    lo = i0 - 2
    call b%coord(lo(1), lo(2), lo(3), xb(1), xb(2), xb(3))
    h = b%dx
    call adm_fields(b, lo, f)
 end associate

end subroutine adm_box

!----------------------------------------------------------------
!+
!  gamma_ij and K_ij (xx xy xz yy yz zz) on the nodes of block b from
!  node lo onwards, filling f(:,:,:,12)
!+
!----------------------------------------------------------------
subroutine adm_fields(b, lo, f)
 type(amr_block), intent(in) :: b
 integer, intent(in) :: lo(3)
 real(dp), intent(out) :: f(:,:,:,:)
 integer :: i, j, k

 do k = 1, size(f, 3)
    do j = 1, size(f, 2)
       do i = 1, size(f, 1)
          f(i, j, k, :) = adm_node(b%u(lo(1)+i-1, lo(2)+j-1, lo(3)+k-1, :))
       enddo
    enddo
 enddo

end subroutine adm_fields

!----------------------------------------------------------------
!+
!  gamma_ij = gt_ij/chi and K_ij = (At_ij + gt_ij K/3)/chi from the
!  conformal state at a node
!+
!----------------------------------------------------------------
pure function adm_node(u) result(f)
 real(dp), intent(in) :: u(:)
 real(dp) :: f(gw_nfield), chi

 chi = max(u(ivar_chi), tiny(chi))
 f(1:6) = u(ivar_gxx:ivar_gxx+5)/chi
 f(7:12) = (u(ivar_Axx:ivar_Axx+5) + u(ivar_gxx:ivar_gxx+5)*u(ivar_K)/3._dp)/chi

end function adm_node

!----------------------------------------------------------------
!+
!  Weyl scalar Psi4 at the point x (zero outside the grid)
!+
!----------------------------------------------------------------
complex(dp) function nr_psi4(x) result(psi4)
 real(dp), intent(in) :: x(3)
 real(dp) :: f(gw_box, gw_box, gw_box, gw_nfield), xb(3), h
 integer :: ierr

 psi4 = (0._dp, 0._dp)
 call adm_box(x, f, xb, h, ierr)
 if (ierr == 0) psi4 = gw_psi4_box(f, xb, h, x)

end function nr_psi4

!----------------------------------------------------------------
!+
!  Integrands of the ADM mass and angular momentum at the point x
!  (see gw_adm_box; zero outside the grid)
!+
!----------------------------------------------------------------
subroutine nr_adm_integrands(x, fm, pk)
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: fm(3), pk(3, 3)
 real(dp) :: f(gw_box, gw_box, gw_box, gw_nfield), xb(3), h
 integer :: ierr

 fm = 0._dp
 pk = 0._dp
 call adm_box(x, f, xb, h, ierr)
 if (ierr == 0) call gw_adm_box(f, xb, h, x, fm, pk)

end subroutine nr_adm_integrands

!----------------------------------------------------------------
!+
!  Curvature criterion from the options: relative second differences of
!  chi and alpha for the conformal formulations
!+
!----------------------------------------------------------------
subroutine set_refinement_criteria()

 call amr_clear_tags()
 tag_curv_tol = amr_curv_tol
 if (iformulation /= iform_ghg) then
    ntag_vars = 2
    tag_vars(1:2) = [ivar_chi, ivar_alpha]
 endif

end subroutine set_refinement_criteria

!----------------------------------------------------------------
!+
!  Set refinement sphere i (centre x, radius r) down to the given level,
!  e.g. following a black hole (applied at the next nr_regrid)
!+
!----------------------------------------------------------------
subroutine nr_set_refine_sphere(i, x, r, level)
 integer, intent(in) :: i, level
 real(dp), intent(in) :: x(3), r

 call amr_set_sphere(i, x, r, level)

end subroutine nr_set_refine_sphere

!----------------------------------------------------------------
!+
!  Rebuild the refined blocks from the refinement criteria and, if given,
!  points xpt(3,npt) of radius rpt that need refinement down to level lpt.
!  The dust source must be set again for the new blocks afterwards
!+
!----------------------------------------------------------------
subroutine nr_regrid(changed, xpt, rpt, lpt)
 logical, intent(out) :: changed
 real(dp), intent(in), optional :: xpt(:,:), rpt(:)
 integer, intent(in), optional :: lpt(:)
 real(dp) :: tw

 changed = .false.
 if (hier%maxlevel <= 0) return
 tw = omp_get_wtime()
 call amr_regrid(hier, amr_tag_default, changed, xpt, rpt, lpt)
 time_regrid = time_regrid + (omp_get_wtime() - tw)
 if (changed) then
    if (allocated(dust)) deallocate(dust)
    allocate(dust(0:hier%nblk))
 endif

end subroutine nr_regrid

!----------------------------------------------------------------
!+
!  Number of refined blocks, and nodes per block and dimension
!+
!----------------------------------------------------------------
integer function nr_nblocks()

 nr_nblocks = hier%nblk

end function nr_nblocks

integer function nr_blocksize()

 nr_blocksize = hier%nb

end function nr_blocksize

!----------------------------------------------------------------
!+
!  Deepest level of refinement allowed (0 = uniform grid)
!+
!----------------------------------------------------------------
integer function nr_maxlevel()

 nr_maxlevel = hier%maxlevel

end function nr_maxlevel

!----------------------------------------------------------------
!+
!  Refined block at level >= 1 with block coordinates c (the block at
!  c covers the nodes c nb .. c nb + nb - 1 of its level, counted from
!  the origin of the root grid; wrapped on periodic grids), or -1
!+
!----------------------------------------------------------------
integer function nr_find_block(level, c)
 integer, intent(in) :: level, c(3)

 nr_find_block = -1
 if (level >= 1 .and. level < hier%nlev) nr_find_block = amr_find(hier, level, c)

end function nr_find_block

!----------------------------------------------------------------
!+
!  Refined block id (1..nr_nblocks): its level, the position of its first
!  node, its grid spacing, its parent (0 = root grid) and its children
!  (-1 = none) in the octants (x,y,z) -> 1 + ix + 2 iy + 4 iz
!+
!----------------------------------------------------------------
subroutine nr_get_block(id, level, origin, dx, parent, child)
 integer, intent(in) :: id
 integer, intent(out) :: level, parent, child(8)
 real(dp), intent(out) :: origin(3), dx(3)

 associate(b => hier%blk(id))
    level = b%level
    origin = [b%x0, b%y0, b%z0]
    dx = [b%dx, b%dy, b%dz]
    parent = b%parent
    child = b%child
 end associate

end subroutine nr_get_block

!----------------------------------------------------------------
!+
!  Metric and its spatial derivatives on the (nb+2)^3 nodes of block id
!  from one node below its first node to one beyond its last. The
!  derivatives are centred differences using the block's ghost cells
!+
!----------------------------------------------------------------
subroutine nr_get_block_metric(id, gcov, gcon, sqrtg, metricderivs)
 integer, intent(in) :: id
 real(dp), intent(out) :: gcov(0:, 0:, :, :, :), gcon(0:, 0:, :, :, :), sqrtg(:,:,:)
 real(dp), intent(out) :: metricderivs(0:, 0:, :, :, :, :)
 type(cartesian_mesh) :: ext
 type(spacetime_grid_type), allocatable :: full
 real(dp), allocatable :: u(:,:,:,:)
 integer :: ng, m, lo, hi

 associate(b => hier%blk(id))
    ! the block with its ghost cells as the interior of a non-periodic mesh
    ng = b%nghost
    m = b%nx + 2*ng
    call mesh_cartesian_init(ext, nx=m, ny=m, nz=m, nghost=0, nvar=b%nvar, dx=b%dx, dy=b%dy, dz=b%dz, &
         x0=b%x0 - ng*b%dx, y0=b%y0 - ng*b%dy, z0=b%z0 - ng*b%dz, &
         bc_x=bc_outgoing, bc_y=bc_outgoing, bc_z=bc_outgoing)
    allocate(u(m, m, m, b%nvar))
    u = b%u
    allocate(full)
    call evolve_export_spacetime_grid(ext, hier%t(b%level), u, full)
    lo = ng
    hi = ng + b%nx + 1
 end associate
 gcov = full%gcov(:, :, lo:hi, lo:hi, lo:hi)
 gcon = full%gcon(:, :, lo:hi, lo:hi, lo:hi)
 sqrtg = full%sqrtg(lo:hi, lo:hi, lo:hi)
 metricderivs = full%metricderivs(:, :, :, lo:hi, lo:hi, lo:hi)

end subroutine nr_get_block_metric

!----------------------------------------------------------------
!+
!  Evolve from the current time to t_end in steps of the root grid
!  limited by the Courant condition and, if courant_expansion > 0, by the
!  volume expansion rate, |alpha K| dt < courant_expansion, on every level.
!  The time left is split into equal steps (no short final step). With
!  maxsteps, stop after that many steps even if t_end is not reached
!+
!----------------------------------------------------------------
subroutine nr_evolve_to(t_end, nsteps, maxsteps)
 real(dp), intent(in) :: t_end
 integer, intent(out), optional :: nsteps
 integer, intent(in), optional :: maxsteps
 real(dp) :: dt, dtmax, tw
 integer :: istep

 tw = omp_get_wtime()
 istep = 0
 do while (nr_time() < t_end)
    if (present(maxsteps)) then
       if (istep >= maxsteps) exit
    endif
    dtmax = min(courant * minval(hier%dx0) / char_speed(grid), nr_dt_expansion())
    dt = equal_step(t_end - nr_time(), dtmax)
    if (enforce_algebraic .and. iformulation /= iform_ghg .and. iformulation /= iform_dummy) then
       call amr_advance(hier, dt, api_rhs, conformal_enforce_algebraic)
    else
       call amr_advance(hier, dt, api_rhs)
    endif
    if (npunc > 0) call track_punctures(dt)
    istep = istep + 1
    call evolve_export_spacetime_grid(hier%blk(0), nr_time(), hier%blk(0)%u, grid)
 enddo
 if (present(nsteps)) nsteps = istep
 time_evolve = time_evolve + (omp_get_wtime() - tw)

end subroutine nr_evolve_to

!----------------------------------------------------------------
!+
!  Size of each of the fewest equal steps, none longer than dtmax,
!  that cover the interval tleft
!+
!----------------------------------------------------------------
pure real(dp) function equal_step(tleft, dtmax) result(dt)
 real(dp), intent(in) :: tleft, dtmax
 integer :: n

 n = max(ceiling(tleft/dtmax - 1.e-10_dp), 1)
 dt = tleft/n

end function equal_step

!----------------------------------------------------------------
!+
!  Accumulated wall-clock times (s) since the start: evolution in total,
!  and within it the right-hand sides, ghost filling (with prolongation),
!  restriction, the per-stage projection and regridding
!+
!----------------------------------------------------------------
subroutine nr_timers(times)
 real(dp), intent(out) :: times(ntime_nr)

 times = [time_evolve, amr_timers(itime_rhs), amr_timers(itime_fill), &
          amr_timers(itime_restrict), amr_timers(itime_post), time_regrid]

end subroutine nr_timers

!----------------------------------------------------------------
!+
!  RHS with the matter source for the metric of the current Runge-Kutta
!  stage, on the root grid or on a refined block
!+
!----------------------------------------------------------------
subroutine api_rhs(mesh_in, t, ustage, dudt)
 class(mesh_type), intent(inout) :: mesh_in
 real(dp), intent(in) :: t
 real(dp), intent(in) :: ustage(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)
 real(dp), intent(out) :: dudt(1-mesh_in%nghost:, 1-mesh_in%nghost:, 1-mesh_in%nghost:, :)
 type(spacetime_grid_type), allocatable :: stage_grid
 real(dp), allocatable :: tm(:,:,:,:,:)
 real(dp) :: f
 integer :: id

 if (vacuum) then
    call evolve_rhs(mesh_in, t, ustage, dudt)
    return
 endif
 id = 0
 select type (mesh_in)
 class is (amr_block)
    id = mesh_in%id
 end select
 allocate(stage_grid)
 call evolve_export_spacetime_grid(mesh_in, t, ustage, stage_grid)
 allocate(tm(0:3, 0:3, mesh_in%nx, mesh_in%ny, mesh_in%nz))
 if (use_dust) then
    ! dust T_munu from the coordinate densities at t (linear in time) in the
    ! metric of this stage
    f = 0._dp
    if (tdust(2) > tdust(1)) f = (t - tdust(1)) / (tdust(2) - tdust(1))
    associate(dd => dust(id))
       call dust_tmunu(stage_grid%gcov, (1._dp - f)*dd%d(:,:,:,1) + f*dd%d(:,:,:,2), &
                       (1._dp - f)*dd%p(:,:,:,:,1) + f*dd%p(:,:,:,:,2), tm)
    end associate
 elseif (id == 0) then
    call host_tmunu(t, stage_grid%gcov, stage_grid%metricderivs, tm)
 else
    write(*,'(a)') ' ERROR: nr_api: refined blocks need the dust source (nr_set_dust_source)'
    stop 1
 endif
 call set_tmunu_source(tm)
 call evolve_rhs(mesh_in, t, ustage, dudt)

end subroutine api_rhs

!----------------------------------------------------------------
!+
!  Set the matter source for the next evolution as dust, given its
!  coordinate densities dens = sqrt(gamma) rho W and mom = dens u_i on the
!  grid at times t0 and t1: the evolution interpolates them linearly in
!  time and computes T_munu in the metric of each Runge-Kutta stage, so
!  that the host is not called at every stage. id is the refined block
!  (on its nb^3 nodes), or the root grid if absent or 0. With refined
!  blocks, every block must be set
!+
!----------------------------------------------------------------
subroutine nr_set_dust_source(t0, dens0, mom0, t1, dens1, mom1, id)
 real(dp), intent(in) :: t0, t1, dens0(:,:,:), mom0(:,:,:,:), dens1(:,:,:), mom1(:,:,:,:)
 integer, intent(in), optional :: id
 integer :: n(3), ib

 ib = 0
 if (present(id)) ib = id
 n = shape(dens0)
 associate(dd => dust(ib))
    if (allocated(dd%d)) then
       if (any(shape(dd%d(:,:,:,1)) /= n)) deallocate(dd%d, dd%p)
    endif
    if (.not. allocated(dd%d)) allocate(dd%d(n(1), n(2), n(3), 2), dd%p(3, n(1), n(2), n(3), 2))
    dd%d(:,:,:,1) = dens0
    dd%d(:,:,:,2) = dens1
    dd%p(:,:,:,:,1) = mom0
    dd%p(:,:,:,:,2) = mom1
 end associate
 tdust = [t0, t1]
 use_dust = .true.

end subroutine nr_set_dust_source

!----------------------------------------------------------------
!+
!  Timestep limit courant_expansion/max(|alpha K|, host_rate) from the
!  expansion rate and, optionally, a rate of change of the matter given by
!  the host (huge if courant_expansion = 0), for the host's own time
!  integration. Level l steps with dt/2^l, so its rate counts 2^-l
!+
!----------------------------------------------------------------
real(dp) function nr_dt_expansion(host_rate)
 real(dp), intent(in), optional :: host_rate
 real(dp) :: rate
 integer :: id

 nr_dt_expansion = huge(1._dp)
 if (courant_expansion > 0._dp) then
    rate = 0._dp
    do id = 0, hier%nblk
       rate = max(rate, evolve_max_expansion(hier%blk(id), hier%blk(id)%u) / 2._dp**hier%blk(id)%level)
    enddo
    if (present(host_rate)) rate = max(rate, host_rate)
    if (rate > 0._dp) nr_dt_expansion = courant_expansion / rate
 endif

end function nr_dt_expansion

!----------------------------------------------------------------
!+
!  Largest coordinate speed of the characteristics on the grid:
!  light speed alpha sqrt(gamma^ii) + |beta^i|, times sqrt(2) for the
!  1+log slicing, whose gauge speed is sqrt(2) times the speed of light
!+
!----------------------------------------------------------------
real(dp) function char_speed(g)
 type(spacetime_grid_type), intent(in) :: g
 real(dp) :: alpha, beta, gamma_ii, vmax
 integer :: i, j, k, d

 vmax = 0._dp
 !$omp parallel do default(shared) collapse(2) private(i, j, k, d, alpha, beta, gamma_ii) &
 !$omp reduction(max:vmax)
 do k = 1, g%nz
    do j = 1, g%ny
       do i = 1, g%nx
          ! g^00 = -1/alpha^2, g^0i = beta^i/alpha^2, g^ij = gamma^ij - beta^i beta^j/alpha^2
          alpha = 1._dp / sqrt(-g%gcon(0, 0, i, j, k))
          do d = 1, 3
             beta = g%gcon(0, d, i, j, k) * alpha**2
             gamma_ii = g%gcon(d, d, i, j, k) + beta**2 / alpha**2
             vmax = max(vmax, alpha * sqrt(gamma_ii) + abs(beta))
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 char_speed = vmax
 if (lapse_gauge_id() == lapse_id_1pluslog) char_speed = sqrt(2._dp) * char_speed

end function char_speed

!----------------------------------------------------------------
!+
!  Metric and its spatial derivatives at the nodes of the root grid
!+
!----------------------------------------------------------------
subroutine nr_get_metric(gcov, gcon, sqrtg, metricderivs)
 real(dp), intent(out) :: gcov(0:, 0:, :, :, :), gcon(0:, 0:, :, :, :), sqrtg(:,:,:)
 real(dp), intent(out) :: metricderivs(0:, 0:, :, :, :, :)

 gcov = grid%gcov
 gcon = grid%gcon
 sqrtg = grid%sqrtg
 metricderivs = grid%metricderivs

end subroutine nr_get_metric

!----------------------------------------------------------------
!+
!  Current time of the NR evolution
!+
!----------------------------------------------------------------
real(dp) function nr_time()

 nr_time = hier%t(0)

end function nr_time

!----------------------------------------------------------------
!+
!  Initial lapse, 3-metric g3 and extrinsic curvature kij on the periodic
!  grid that satisfy the discrete Hamiltonian and momentum constraints for
!  dust with coordinate densities dens = sqrt(gamma) rho W and mom = dens u_i
!  (conformally flat, with uniform alpha K = kmean on the slice of the
!  longitudinal gauge; see constraint_solver). If get_tmunu is given, the
!  matter source at each iteration is the host's T_munu at time t for the
!  trial metric. Returns the number of iterations and the final relative
!  residuals
!+
!----------------------------------------------------------------
subroutine nr_solve_constraints(n, origin, dx, dens, mom, alpha, g3, kij, kmean, niter, hrel, mrel, ierr, &
                                t, get_tmunu)
 use constraint_solver, only: solve_constraints, islice_long
 integer, intent(in) :: n(3)
 real(dp), intent(in) :: origin(3), dx(3), dens(:,:,:), mom(:,:,:,:)
 real(dp), intent(out) :: alpha(:,:,:), g3(:,:,:,:,:), kij(:,:,:,:,:), kmean, hrel, mrel
 integer, intent(out) :: niter, ierr
 real(dp), intent(in), optional :: t
 procedure(tmunu_func), optional :: get_tmunu

 call solve_constraints(n, dx, origin, fd_order, islice_long, dens, mom, 1.e-12_dp, 50, &
      alpha, g3, kij, kmean, niter, hrel, mrel, ierr, t, get_tmunu)

end subroutine nr_solve_constraints

!----------------------------------------------------------------
!+
!  L2 norm of the constraints and optionally the L1 norms (mean absolute
!  value) of the Hamiltonian constraint and of the magnitude of the
!  momentum constraint. On the root grid alone the matter source is the
!  host's T_munu for the current metric; with refined blocks it is the
!  dust source, and the norms are volume averages over the nodes of each
!  level not covered by a finer level. Optionally returns the constraints
!  at the nodes of the root grid, fields(1:ncon,i,j,k) with H first and
!  M_i next (conformal formulations, root grid only; untouched otherwise).
!  With refined blocks and tracked punctures, shell(2) = [rmin, rmax]
!  also returns the L2 norms hshell of H and mshell of |M| over the nodes
!  whose distance to the nearest puncture lies between rmin and rmax
!+
!----------------------------------------------------------------
subroutine nr_constraints(cnorm, hnorm, mnorm, fields, shell, hshell, mshell)
 real(dp), intent(out) :: cnorm
 real(dp), intent(out), optional :: hnorm, mnorm
 real(dp), intent(inout), optional :: fields(:,:,:,:)
 real(dp), intent(in), optional :: shell(2)
 real(dp), intent(out), optional :: hshell, mshell
 real(dp) :: sums(7), rsh(2)
 integer :: id

 if (hier%nblk == 0 .or. .not. (use_dust .or. vacuum)) then
    if (.not. vacuum) then
       call host_tmunu(nr_time(), grid%gcov, grid%metricderivs, tmunu)
       call set_tmunu_source(tmunu)
    endif
    if (present(fields) .and. iformulation /= iform_ghg) then
       call evolve_constraints(hier%blk(0), nr_time(), hier%blk(0)%u, cnorm, hnorm=hnorm, mnorm=mnorm, &
                               fields=fields)
    else
       call evolve_constraints(hier%blk(0), nr_time(), hier%blk(0)%u, cnorm, hnorm=hnorm, mnorm=mnorm)
    endif
    return
 endif
 ! sums of volume, |H| dV, |M| dV and C^2 dV, then the volume, H^2 dV and
 ! |M|^2 dV within the shell about the punctures
 rsh = [huge(1._dp), -huge(1._dp)]
 if (present(shell)) rsh = shell
 sums = 0._dp
 ! the root grid (parallel loops within), then the blocks in parallel,
 ! each with its own matter source
 call add_block_constraints(hier%blk(0), rsh, sums)
 !$omp parallel do default(shared) private(id) reduction(+:sums) schedule(dynamic)
 do id = 1, hier%nblk
    call set_block_source(.true.)
    call add_block_constraints(hier%blk(id), rsh, sums)
    call set_block_source(.false.)
 enddo
 !$omp end parallel do
 cnorm = sqrt(sums(4) / sums(1))
 if (present(hnorm)) hnorm = sums(2) / sums(1)
 if (present(mnorm)) mnorm = sums(3) / sums(1)
 if (present(hshell)) hshell = sqrt(sums(6) / max(sums(5), tiny(1._dp)))
 if (present(mshell)) mshell = sqrt(sums(7) / max(sums(5), tiny(1._dp)))

end subroutine nr_constraints

!----------------------------------------------------------------
!+
!  Add the volume, |H| dV, |M| dV and the sum of the squared constraints
!  dV over the nodes of a block not covered by a finer level, with the
!  dust source at the end of the step, and the volume, H^2 dV and |M|^2 dV
!  over those nodes whose distance to the nearest puncture lies between
!  rsh(1) and rsh(2)
!+
!----------------------------------------------------------------
subroutine add_block_constraints(b, rsh, sums)
 type(amr_block), intent(inout) :: b
 real(dp), intent(in) :: rsh(2)
 real(dp), intent(inout) :: sums(7)
 real(dp), allocatable :: fields(:,:,:,:)
 logical, allocatable :: mask(:,:,:)
 real(dp) :: dvol, hh, mm, x(3), r
 integer :: i, j, k

 allocate(fields(16, b%nx, b%ny, b%nz), mask(b%nx, b%ny, b%nz))
 call block_constraint_fields(b, fields)
 call amr_covered(hier, b%id, mask)
 dvol = b%dx * b%dy * b%dz
 do k = 1, b%nz
    do j = 1, b%ny
       do i = 1, b%nx
          if (.not. mask(i, j, k)) cycle
          hh = fields(1, i, j, k)**2
          mm = sum(fields(2:4, i, j, k)**2)
          sums(1) = sums(1) + dvol
          sums(2) = sums(2) + dvol * sqrt(hh)
          sums(3) = sums(3) + dvol * sqrt(mm)
          sums(4) = sums(4) + dvol * sum(fields(:, i, j, k)**2)
          if (npunc < 1) cycle
          call b%coord(i, j, k, x(1), x(2), x(3))
          r = minval(norm2(spread(x, 2, npunc) - xpunc(:, 1:npunc), dim=1))
          if (r < rsh(1) .or. r > rsh(2)) cycle
          sums(5) = sums(5) + dvol
          sums(6) = sums(6) + dvol * hh
          sums(7) = sums(7) + dvol * mm
       enddo
    enddo
 enddo

end subroutine add_block_constraints

!----------------------------------------------------------------
!+
!  Constraint fields of evolve_constraints (H, M^i, ...) at the interior
!  nodes of block b, with the matter source of the block (in vacuum the
!  source was cleared at the start)
!+
!----------------------------------------------------------------
subroutine block_constraint_fields(b, fields)
 type(amr_block), intent(inout) :: b
 real(dp), intent(out) :: fields(:,:,:,:)
 type(spacetime_grid_type), allocatable :: g
 real(dp), allocatable :: u(:,:,:,:), tm(:,:,:,:,:)
 real(dp) :: cnorm

 allocate(u, source=b%u)
 if (.not. vacuum) then
    allocate(g, tm(0:3, 0:3, b%nx, b%ny, b%nz))
    call evolve_export_spacetime_grid(b, hier%t(b%level), u, g)
    call dust_tmunu(g%gcov, dust(b%id)%d(:,:,:,2), dust(b%id)%p(:,:,:,:,2), tm)
    call set_tmunu_source(tm)
 endif
 fields = 0._dp
 call evolve_constraints(b, hier%t(b%level), u, cnorm, fields=fields)

end subroutine block_constraint_fields

!----------------------------------------------------------------
!+
!  Fields for visualisation at the interior nodes of block b (conformal
!  formulations), q(:,:,:,nvis) in the order of vis_labels: the
!  coordinate velocity of the normal observers, -beta^i (near a puncture,
!  its velocity), r Psi4 (real and imaginary parts, about the origin), the invariants of the electric
!  and magnetic parts of the Weyl tensor E_ij E^ij, B_ij B^ij and
!  E_ij B^ij, the Kretschmann scalar 8 (E_ij E^ij - B_ij B^ij) (in
!  vacuum), the Hamiltonian constraint and the norm of the momentum
!  constraint
!+
!----------------------------------------------------------------
subroutine block_vis_fields(b, q)
 type(amr_block), intent(inout) :: b
 real(dp), intent(out) :: q(:,:,:,:)
 real(dp), allocatable :: f(:,:,:,:), fields(:,:,:,:)
 real(dp) :: x(3), inv(3)
 complex(dp) :: psi4
 integer :: i, j, k
 ! nodes beyond each node used by the curvature stencils
 integer, parameter :: ns = 2

 allocate(f(b%nx+2*ns, b%ny+2*ns, b%nz+2*ns, gw_nfield), fields(16, b%nx, b%ny, b%nz))
 call adm_fields(b, [1, 1, 1] - ns, f)
 !$omp parallel do default(shared) collapse(2) private(i, j, k, x, psi4, inv)
 do k = 1, b%nz
    do j = 1, b%ny
       do i = 1, b%nx
          call b%coord(i, j, k, x(1), x(2), x(3))
          call gw_weyl_node(f, i+ns, j+ns, k+ns, b%dx, x, psi4, inv)
          q(i, j, k, 1:3) = -b%u(i, j, k, ivar_betax:ivar_betaz)
          q(i, j, k, 4:5) = norm2(x)*[real(psi4), aimag(psi4)]
          q(i, j, k, 6:8) = inv
          q(i, j, k, 9) = 8._dp*(inv(1) - inv(2))
       enddo
    enddo
 enddo
 !$omp end parallel do
 call block_constraint_fields(b, fields)
 q(:,:,:,10) = fields(1,:,:,:)
 q(:,:,:,11) = sqrt(sum(fields(2:4,:,:,:)**2, dim=1))

end subroutine block_vis_fields

!----------------------------------------------------------------
!+
!  Name of the formulation in use
!+
!----------------------------------------------------------------
function nr_formulation() result(name)
 character(len=32) :: name

 name = get_formulation_name()

end function nr_formulation

!----------------------------------------------------------------
!+
!  Release the grid and the matter source
!+
!----------------------------------------------------------------
subroutine nr_finalise()

 if (allocated(tmunu)) deallocate(tmunu)
 if (allocated(dust)) deallocate(dust)
 use_dust = .false.
 vacuum = .false.
 npunc = 0
 call amr_destroy(hier)
 call clear_tmunu_source()
 host_tmunu => null()

end subroutine nr_finalise

!----------------------------------------------------------------
!+
!  Write a snapshot of the grid and the state to a file in the Phantom
!  dump format (amr_dump), with the punctures as sink particles and, if
!  given, the host's reals aux (e.g. the state of its diagnostics), from
!  which nr_restart_from_dump continues the evolution
!+
!----------------------------------------------------------------
subroutine nr_write_dump(filename, ierr, aux)
 character(len=*), intent(in) :: filename
 integer, intent(out) :: ierr
 real(dp), intent(in), optional :: aux(:)
 type(dump_h) :: hdr
 real(dp) :: xsink(5, npunc)
 real(dp), allocatable :: auxw(:)
 type(amr_fields), allocatable :: vis(:)
 integer :: i, id, ierrs(2)

 hdr = allocate_header(nint=maxphead, nreal=maxphead, err=ierr)
 if (ierr /= 0) return
 ierrs = 0
 call add_to_iheader(iformulation, 'iform', hdr, ierrs(1))
 if (npunc > 0) call add_to_rheader(reshape(bpunc(:, 1:npunc), [3*npunc]), 'bpunc', hdr, ierrs(2))
 ! sink radius m/2: the horizon in isotropic coordinates
 do i = 1, npunc
    xsink(:, i) = [xpunc(:, i), mpunc(i), 0.5_dp*mpunc(i)]
 enddo
 if (present(aux)) then
    auxw = aux
 else
    allocate(auxw(0))
 endif
 ! curvature and constraints for visualisation (conformal formulations)
 if (iformulation /= iform_ghg .and. iformulation /= iform_dummy) then
    allocate(vis(0:hier%nblk))
    do id = 0, hier%nblk
       associate(b => hier%blk(id))
          allocate(vis(id)%q(b%nx, b%ny, b%nz, nvis))
          call block_vis_fields(b, vis(id)%q)
       end associate
    enddo
    call amr_dump_write(hier, filename, dump_fileid(), var_labels(), hfact_dump, hdr, xsink, auxw, ierr, &
         extra=vis, extra_labels=vis_labels)
 else
    call amr_dump_write(hier, filename, dump_fileid(), var_labels(), hfact_dump, hdr, xsink, auxw, ierr)
 endif
 if (ierr == 0) ierr = count(ierrs /= 0)

end subroutine nr_write_dump

!----------------------------------------------------------------
!+
!  Set up the grid and the state from a dump written by nr_write_dump,
!  with the same options (formulation, block size), and return the
!  host's reals aux. A run with punctures continues in vacuum
!+
!----------------------------------------------------------------
subroutine nr_restart_from_dump(filename, aux, ierr)
 character(len=*), intent(in) :: filename
 real(dp), allocatable, intent(out) :: aux(:)
 integer, intent(out) :: ierr
 type(dump_h) :: hdr
 real(dp), allocatable :: xsink(:,:)
 real(dp) :: dx(3), origin(3), t, b(3*max_punc)
 integer :: iu, n(3), nb, nvar, iform, ierrs(4)

 call amr_dump_open(filename, iu, hdr, ierr)
 if (ierr /= 0) return
 ierrs = 0
 call amr_dump_grid(hdr, n, dx, origin, nb, nvar, t, ierrs(1))
 call extract('iform', iform, hdr, ierrs(2))
 call extract('nptmass', npunc, hdr, ierrs(3))
 b = 0._dp
 if (ierrs(3) == 0 .and. npunc > 0 .and. npunc <= max_punc) &
    call extract('bpunc', b(1:3*npunc), hdr, ierrs(4))
 call free_header(hdr, ierr)
 if (any(ierrs /= 0) .or. npunc > max_punc) then
    write(*,'(a)') ' ERROR: missing or bad header entries in '//trim(filename)
    ierr = 1
 else
    call init_hierarchy(n, origin, dx, t, ierr)
    if (ierr == 0 .and. (iform /= iformulation .or. nvar /= hier%nvar .or. nb /= hier%nb)) then
       write(*,'(a)') ' ERROR: '//trim(filename)//' was written with another formulation or block size'
       ierr = 2
    endif
 endif
 if (ierr /= 0) then
    close(iu)
    return
 endif
 call amr_dump_read(hier, iu, var_labels(), xsink, aux, ierr)
 if (ierr /= 0) return

 npunc = size(xsink, 2)
 xpunc(:, 1:npunc) = xsink(1:3, :)
 mpunc(1:npunc) = xsink(4, :)
 bpunc(:, 1:npunc) = reshape(b(1:3*npunc), [3, npunc])
 vacuum = (npunc > 0)
 if (vacuum) call clear_tmunu_source()
 allocate(dust(0:hier%nblk))
 call amr_clear_tags()
 call set_refine_spheres()
 call evolve_export_spacetime_grid(hier%blk(0), t, hier%blk(0)%u, grid)
 write(*,'(a,a,a,f10.3,a,i0,a)') ' restarted from ', trim(filename), ' at t = ', t, ' with ', hier%nblk, &
      ' refined blocks'

end subroutine nr_restart_from_dump

!----------------------------------------------------------------
!+
!  File identifier of the dumps; "Phantom" tells splash the format
!+
!----------------------------------------------------------------
function dump_fileid() result(fileid)
 character(len=100) :: fileid

 fileid = 'FT:Phantom format: NR AMR grid ('//trim(get_formulation_name())//')'

end function dump_fileid

!----------------------------------------------------------------
!+
!  Names of the evolved variables
!+
!----------------------------------------------------------------
function var_labels() result(labels)
 character(len=16), allocatable :: labels(:)
 integer :: iv

 allocate(labels(hier%nvar))
 do iv = 1, hier%nvar
    labels(iv) = evolve_var_label(iv)
 enddo

end function var_labels

!----------------------------------------------------------------
!+
!  Write and read the NR options in the host's input file
!+
!----------------------------------------------------------------
subroutine nr_write_options(iunit)
 integer, intent(in) :: iunit

 call write_options_evolve(iunit)

end subroutine nr_write_options

subroutine nr_read_options(db, nerr)
 type(inopts), intent(inout) :: db(:)
 integer, intent(inout) :: nerr

 call read_options_evolve(db, nerr)

end subroutine nr_read_options

end module nr_api
