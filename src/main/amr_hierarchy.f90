!--------------------------------------------------------------------------!
! NR code — block-structured adaptive mesh refinement
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module amr_hierarchy
!
! A hierarchy of vertex-centred meshes refined by factors of 2:
!
!  - level 0 (the root) is a single uniform mesh of n0 nodes per dimension
!    that fills its own ghost cells from its boundary conditions (periodic,
!    outgoing or Sommerfeld), exactly as an unrefined run;
!  - level l >= 1 is a set of blocks of nb^3 nodes with spacing dx0/2^l,
!    arranged as an octree: a block at level l covers the octant of a
!    region of nb^3 nodes at level l-1 (a block, or a "root block" of the
!    root mesh), and a refined region is always split into all 8 children.
!
! Nodes are labelled by global indices at each level, F = 0..n0*2^l - 1, at
! x = origin + F dx0/2^l, so that fine node 2F coincides with coarse node F.
! A block at block coordinates c holds nodes F = c nb .. c nb + nb - 1 as its
! interior (1..nb locally), plus nghost ghost layers.
!
! Ghost nodes of a block are copied from the interior of the neighbouring
! block on the same level if there is one; otherwise they are prolongated
! from the parent level by 6-point (5th-order) Lagrange interpolation in
! each direction, using the parent's 3rd-order RK4 dense output at the time
! of the stage (Berger-Oliger time interpolation). The proper nesting rule,
! enforced at regridding, is that the 26 neighbours of every refined block
! exist, so the interpolation stencils always lie in the parent level.
!
! Each level takes RK4 steps with dt_l = dt_0/nsub^l (nsub = 2 subcycles,
! so that every level has the same Courant number). After the finer level
! has caught up, its values are injected into the coincident nodes of the
! coarse level (restriction).
!
! :References: Berger & Oliger (1984), J. Comput. Phys. 53, 484;
!              Schnetter, Hawley & Hawke (2004), Class. Quantum Grav. 21, 1465
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, matter_source, omp_lib
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_fill_ghosts
 use matter_source, only: set_block_source
 use omp_lib, only: omp_get_wtime
 implicit none

 integer, parameter, public :: amr_maxlev = 20

 !--a mesh block; level 0 is the root mesh
 type, extends(cartesian_mesh), public :: amr_block
  integer :: id = 0                         ! index in the block list (0 = root)
  integer :: level = 0
  integer :: c(3) = 0                       ! block coordinates at its level
  integer :: parent = -1                    ! parent block (0 = root)
  integer :: child(0:7) = -1                ! children (-1 = none)
  integer :: nbr(-1:1, -1:1, -1:1) = -1     ! neighbours on the same level
  real(dp), allocatable :: u0(:,:,:,:)      ! interior state at the start of the step
  real(dp), allocatable :: k(:,:,:,:,:)     ! RK4 stage derivatives (interior)
  real(dp), allocatable :: dudt(:,:,:,:)    ! RHS workspace, including ghosts
 contains
  procedure :: fill_ghosts => amr_block_fill_ghosts
 end type amr_block

 type, public :: amr_grid
  integer :: nb = 8                         ! nodes per block and dimension
  integer :: nsub = 2                       ! time steps per parent step
  integer :: maxlevel = 0                   ! deepest allowed level
  integer :: nlev = 1                       ! levels in use (0..nlev-1)
  integer :: nvar = 0, nghost = 3
  integer :: n0(3) = 0                      ! root nodes per dimension
  integer :: nroot(3) = 1                   ! root blocks per dimension
  logical :: periodic(3) = .true.
  real(dp) :: origin(3) = 0._dp, dx0(3) = 1._dp
  integer :: nblk = 0                       ! blocks 1..nblk, sorted by level
  type(amr_block), allocatable :: blk(:)    ! blk(0) is the root mesh
  integer :: first(0:amr_maxlev) = 1, last(0:amr_maxlev) = 0
  integer, allocatable :: map1(:,:,:)       ! level-1 block at each level-1 block position
  ! time of each level, and start time and size of its current step
  real(dp) :: t(0:amr_maxlev) = 0._dp, t0(0:amr_maxlev) = 0._dp, dt(0:amr_maxlev) = 0._dp
 end type amr_grid

 !--a growable list of block positions (packed into keys)
 type :: list_t
  integer :: n = 0
  integer(kind=8), allocatable :: key(:)
 end type list_t

 !--right-hand side on one block (the same interface as the uniform integrators)
 abstract interface
  subroutine amr_rhs_func(mesh, t, u, dudt)
   import mesh_type, dp
   class(mesh_type), intent(inout) :: mesh
   real(dp), intent(in) :: t
   real(dp), intent(in) :: u(:,:,:,:)
   real(dp), intent(out) :: dudt(:,:,:,:)
  end subroutine amr_rhs_func
  !--refinement flag for the region of nb^3 nodes of level l at block
  !  coordinates c, held by block id from local index off+1 (off = 0 for a
  !  block, the position of the root block within the root mesh for l = 0)
  subroutine amr_tag_func(g, l, c, id, off, refine)
   import amr_grid
   type(amr_grid), intent(in) :: g
   integer, intent(in) :: l, c(3), id, off(3)
   logical, intent(out) :: refine
  end subroutine amr_tag_func
  !--projection of the state of one block after each Runge-Kutta stage
  !  (on its interior nodes)
  subroutine amr_post_func(mesh)
   import mesh_type
   class(mesh_type), intent(inout) :: mesh
  end subroutine amr_post_func
 end interface

 public :: amr_rhs_func, amr_tag_func, amr_post_func
 public :: amr_init, amr_destroy, amr_find, amr_fill_level, amr_fill_all, amr_restrict
 public :: amr_advance, amr_regrid, amr_dx, amr_covered, amr_block_ranges, amr_build_from_blocks
 public :: amr_timers, itime_rhs, itime_fill, itime_restrict, itime_post, ntimers

 private

 ! accumulated wall-clock time (s) of the right-hand sides, ghost filling
 ! (with prolongation), restriction and the per-stage projection
 integer, parameter :: itime_rhs = 1, itime_fill = 2, itime_restrict = 3, itime_post = 4, ntimers = 4
 real(dp) :: amr_timers(ntimers) = 0._dp

 ! 6-point Lagrange weights for the midpoint of nodes 0 and 1 (nodes -2..3)
 real(dp), parameter :: wmid(6) = [3._dp, -25._dp, 150._dp, 150._dp, -25._dp, 3._dp] / 256._dp

contains

!----------------------------------------------------------------
!+
!  Ghost cells of a block: the root fills its own from its boundary
!  conditions; those of refined blocks are filled by the hierarchy
!  (amr_fill_level) before the right-hand side is evaluated
!+
!----------------------------------------------------------------
subroutine amr_block_fill_ghosts(self)
 class(amr_block), intent(inout) :: self

 if (self%level == 0) call mesh_cartesian_fill_ghosts(self)

end subroutine amr_block_fill_ghosts

!----------------------------------------------------------------
!+
!  Set up the hierarchy with the root mesh only: n(3) nodes with spacing
!  dx(3) from origin, boundary conditions bc(3) (mesh_base), blocks of nb
!  nodes, at most maxlevel levels of refinement and nsub time steps per
!  parent step (2, or 1 for every level at the time step of the finest)
!+
!----------------------------------------------------------------
subroutine amr_init(g, n, dx, origin, bc, nvar, nb, maxlevel, nsub, ierr, nghost)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: n(3), bc(3), nvar, nb, maxlevel, nsub
 real(dp), intent(in) :: dx(3), origin(3)
 integer, intent(out) :: ierr
 integer, intent(in), optional :: nghost

 call amr_destroy(g)
 ierr = 0
 if (maxlevel > 0 .and. any(mod(n, nb) /= 0)) then
    write(*,'(a,3(1x,i0),a,i0)') ' ERROR: amr root nodes', n, ' not a multiple of the block size ', nb
    ierr = 1
    return
 endif
 if (maxlevel > amr_maxlev .or. nb < 8 .or. mod(nb, 2) /= 0) then
    write(*,'(a)') ' ERROR: amr needs an even block size nb >= 8 and maxlevel <= amr_maxlev'
    ierr = 2
    return
 endif
 g%nb = nb
 g%nsub = nsub
 g%nghost = 3
 if (present(nghost)) g%nghost = max(nghost, 3)
 g%maxlevel = maxlevel
 g%nvar = nvar
 g%n0 = n
 g%nroot = max(n / nb, 1)
 g%periodic = (bc == bc_periodic)
 g%origin = origin
 g%dx0 = dx
 g%nlev = 1
 g%nblk = 0
 g%first = 1
 g%last = 0
 g%first(0) = 0
 g%last(0) = 0
 g%t = 0._dp
 g%t0 = 0._dp
 g%dt = 0._dp
 allocate(g%blk(0:0))
 call mesh_cartesian_init(g%blk(0), nx=n(1), ny=n(2), nz=n(3), nghost=g%nghost, nvar=nvar, &
      dx=dx(1), dy=dx(2), dz=dx(3), x0=origin(1), y0=origin(2), z0=origin(3), &
      bc_x=bc(1), bc_y=bc(2), bc_z=bc(3))
 g%blk(0)%level = 0
 call alloc_block_storage(g%blk(0))
 allocate(g%map1(0:2*g%nroot(1)-1, 0:2*g%nroot(2)-1, 0:2*g%nroot(3)-1))
 g%map1 = -1

end subroutine amr_init

!----------------------------------------------------------------
!+
!  Release the hierarchy
!+
!----------------------------------------------------------------
subroutine amr_destroy(g)
 type(amr_grid), intent(inout) :: g

 if (allocated(g%blk)) deallocate(g%blk)
 if (allocated(g%map1)) deallocate(g%map1)
 g%nblk = 0
 g%nlev = 1

end subroutine amr_destroy

!----------------------------------------------------------------
!+
!  Allocate the fields, step-start state and stage derivatives of a block
!+
!----------------------------------------------------------------
subroutine alloc_block_storage(b)
 type(amr_block), intent(inout) :: b

 call b%allocate_fields()
 allocate(b%u0(b%nx, b%ny, b%nz, b%nvar), b%k(b%nx, b%ny, b%nz, b%nvar, 4))
 allocate(b%dudt, mold=b%u)
 b%u0 = 0._dp
 b%k = 0._dp
 b%dudt = 0._dp

end subroutine alloc_block_storage

!----------------------------------------------------------------
!+
!  Grid spacing of level l
!+
!----------------------------------------------------------------
function amr_dx(g, l) result(dx)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l
 real(dp) :: dx(3)

 dx = g%dx0 / 2._dp**l

end function amr_dx

!----------------------------------------------------------------
!+
!  Floor of a/b for b > 0 (also for negative a)
!+
!----------------------------------------------------------------
elemental integer function floor_div(a, b)
 integer, intent(in) :: a, b

 floor_div = (a - modulo(a, b)) / b

end function floor_div

!----------------------------------------------------------------
!+
!  Octant (0..7) of block coordinates c within the parent region
!+
!----------------------------------------------------------------
pure integer function octant(c)
 integer, intent(in) :: c(3)

 octant = modulo(c(1), 2) + 2*modulo(c(2), 2) + 4*modulo(c(3), 2)

end function octant

!----------------------------------------------------------------
!+
!  Wrap block coordinates c at level l into the domain; inside is false
!  if they lie beyond a non-periodic boundary
!+
!----------------------------------------------------------------
subroutine wrap_block(g, l, c, inside)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l
 integer, intent(inout) :: c(3)
 logical, intent(out) :: inside
 integer :: d, nl

 inside = .true.
 do d = 1, 3
    nl = g%nroot(d) * 2**l
    if (g%periodic(d)) then
       c(d) = modulo(c(d), nl)
    elseif (c(d) < 0 .or. c(d) >= nl) then
       inside = .false.
    endif
 enddo

end subroutine wrap_block

!----------------------------------------------------------------
!+
!  Block at level l >= 1 with block coordinates c (wrapped periodically),
!  or -1 if there is none; 0 (the root) for l = 0
!+
!----------------------------------------------------------------
integer function amr_find(g, l, cin) result(id)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l, cin(3)
 integer :: c(3), lev
 logical :: inside

 id = -1
 c = cin
 call wrap_block(g, l, c, inside)
 if (.not. inside) return
 if (l == 0) then
    id = 0
    return
 endif
 id = g%map1(ishft(c(1), 1-l), ishft(c(2), 1-l), ishft(c(3), 1-l))
 do lev = 2, l
    if (id < 0) return
    id = g%blk(id)%child(octant(ishft(c, lev-l)))
 enddo

end function amr_find

!----------------------------------------------------------------
!+
!  Weights of the 3rd-order dense output of classical RK4 at a fraction
!  theta of the step, u(theta) = u0 + dt sum_s b_s k_s
!+
!----------------------------------------------------------------
pure function dense_weights(theta) result(b)
 real(dp), intent(in) :: theta
 real(dp) :: b(4)

 b(1) = theta - 1.5_dp*theta**2 + (2._dp/3._dp)*theta**3
 b(2) = theta**2 - (2._dp/3._dp)*theta**3
 b(3) = b(2)
 b(4) = -0.5_dp*theta**2 + (2._dp/3._dp)*theta**3

end function dense_weights

!----------------------------------------------------------------
!+
!  Values of level l at global node indices lo..hi (wrapped periodically)
!  at time t, from the dense output of its current step (or from the
!  current state if t is the end of the step)
!+
!----------------------------------------------------------------
subroutine coarse_patch(g, l, lo, hi, t, patch)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l, lo(3), hi(3)
 real(dp), intent(in) :: t
 real(dp), intent(out) :: patch(lo(1):, lo(2):, lo(3):, :)
 real(dp) :: b(4), fac(4)
 integer :: f(3), c(3), loc(3), e(3), id, nl(3), bs(3), s, d, si, sj, sk, ns(3)
 integer :: sa(maxval(hi - lo)/g%nb + 2, 3), sb(maxval(hi - lo)/g%nb + 2, 3)
 logical :: dense, inside

 dense = (g%dt(l) > 0._dp .and. t < g%t(l) - 1.e-12_dp*g%dt(l))
 b = 0._dp
 if (dense) b = dense_weights((t - g%t0(l)) / g%dt(l))
 fac = g%dt(l) * b
 nl = g%n0 * 2**l
 ! the patch is copied in boxes that each lie within one source block
 bs = g%nb
 if (l == 0) bs = nl
 do d = 1, 3
    call segments(lo(d), hi(d), bs(d), sa(:, d), sb(:, d), ns(d))
 enddo
 do sk = 1, ns(3)
    do sj = 1, ns(2)
       do si = 1, ns(1)
          f = [sa(si, 1), sa(sj, 2), sa(sk, 3)]
          e = [sb(si, 1), sb(sj, 2), sb(sk, 3)] - f
          where (g%periodic) f = modulo(f, nl)
          if (l == 0) then
             id = 0
             loc = f + 1
             inside = all(loc >= 1 .and. loc + e <= nl)
          else
             c = floor_div(f, g%nb)
             id = amr_find(g, l, c)
             loc = f - c*g%nb + 1
             inside = (id >= 0)
          endif
          if (.not. inside) then
             write(*,'(a,i0,a,3(1x,i0))') ' ERROR: amr proper nesting violated at level ', l, &
                  ', node', f
             stop 1
          endif
          e = loc + e
          associate(bk => g%blk(id), &
                    p => patch(sa(si, 1):sb(si, 1), sa(sj, 2):sb(sj, 2), sa(sk, 3):sb(sk, 3), :))
             if (dense) then
                p = bk%u0(loc(1):e(1), loc(2):e(2), loc(3):e(3), :)
                do s = 1, 4
                   if (fac(s) == 0._dp) cycle
                   p = p + fac(s)*bk%k(loc(1):e(1), loc(2):e(2), loc(3):e(3), :, s)
                enddo
             else
                p = bk%u(loc(1):e(1), loc(2):e(2), loc(3):e(3), :)
             endif
          end associate
       enddo
    enddo
 enddo

end subroutine coarse_patch

!----------------------------------------------------------------
!+
!  Split the index range lo..hi into ns segments sa(i)..sb(i) that each
!  lie within one interval [m bs, (m+1) bs - 1]
!+
!----------------------------------------------------------------
pure subroutine segments(lo, hi, bs, sa, sb, ns)
 integer, intent(in) :: lo, hi, bs
 integer, intent(out) :: sa(:), sb(:), ns

 ns = 1
 sa(1) = lo
 sb(1) = min(hi, (floor_div(lo, bs) + 1)*bs - 1)
 do while (sb(ns) < hi)
    ns = ns + 1
    sa(ns) = sb(ns-1) + 1
    sb(ns) = min(hi, sa(ns) + bs - 1)
 enddo

end subroutine segments

!----------------------------------------------------------------
!+
!  Coarse node range needed to interpolate fine nodes fa..fb
!+
!----------------------------------------------------------------
subroutine patch_range(fa, fb, lo, hi)
 integer, intent(in) :: fa(3), fb(3)
 integer, intent(out) :: lo(3), hi(3)

 lo = floor_div(fa - 1, 2) - 2
 hi = floor_div(fb + 1, 2) + 2

end subroutine patch_range

!----------------------------------------------------------------
!+
!  Values at the fine global nodes fa..fb (out(1,1,1,:) at fa) from the
!  coarse patch: injection at coincident nodes, 6-point Lagrange at
!  midpoints, applied one direction at a time
!+
!----------------------------------------------------------------
subroutine prolong_box(fa, fb, lo, patch, out)
 integer, intent(in) :: fa(3), fb(3), lo(3)
 real(dp), intent(in) :: patch(lo(1):, lo(2):, lo(3):, :)
 real(dp), intent(out) :: out(:,:,:,:)
 real(dp), allocatable :: tx(:,:,:,:), ty(:,:,:,:)
 real(dp) :: wx(6, fa(1):fb(1)), wy(6, fa(2):fb(2)), wz(6, fa(3):fb(3))
 integer :: cx(fa(1):fb(1)), cy(fa(2):fb(2)), cz(fa(3):fb(3))
 integer :: nx(fa(1):fb(1)), ny(fa(2):fb(2)), nz(fa(3):fb(3))
 integer :: clo(3), chi(3), i, j, k, iv, m

 call line_weights(fa(1), fb(1), cx, nx, wx)
 call line_weights(fa(2), fb(2), cy, ny, wy)
 call line_weights(fa(3), fb(3), cz, nz, wz)
 clo = [minval(cx), minval(cy), minval(cz)]
 chi = [maxval(cx + nx), maxval(cy + ny), maxval(cz + nz)] - 1
 allocate(tx(fa(1):fb(1), clo(2):chi(2), clo(3):chi(3), size(patch, 4)))
 allocate(ty(fa(1):fb(1), fa(2):fb(2), clo(3):chi(3), size(patch, 4)))
 do iv = 1, size(patch, 4)
    ! along x
    do k = clo(3), chi(3)
       do j = clo(2), chi(2)
          do i = fa(1), fb(1)
             tx(i, j, k, iv) = 0._dp
             do m = 1, nx(i)
                tx(i, j, k, iv) = tx(i, j, k, iv) + wx(m, i)*patch(cx(i)+m-1, j, k, iv)
             enddo
          enddo
       enddo
    enddo
    ! along y
    do k = clo(3), chi(3)
       do j = fa(2), fb(2)
          ty(:, j, k, iv) = 0._dp
          do m = 1, ny(j)
             ty(:, j, k, iv) = ty(:, j, k, iv) + wy(m, j)*tx(:, cy(j)+m-1, k, iv)
          enddo
       enddo
    enddo
    ! along z
    do k = fa(3), fb(3)
       out(:, :, k-fa(3)+1, iv) = 0._dp
       do m = 1, nz(k)
          out(:, :, k-fa(3)+1, iv) = out(:, :, k-fa(3)+1, iv) + wz(m, k)*ty(:, :, cz(k)+m-1, iv)
       enddo
    enddo
 enddo

end subroutine prolong_box

!----------------------------------------------------------------
!+
!  One-dimensional prolongation weights of the fine nodes fa..fb: the
!  value at fine node f is sum_m w(m,f) u(c0(f)+m-1) over the n(f) coarse
!  nodes from c0(f)
!+
!----------------------------------------------------------------
pure subroutine line_weights(fa, fb, c0, n, w)
 integer, intent(in) :: fa, fb
 integer, intent(out) :: c0(fa:fb), n(fa:fb)
 real(dp), intent(out) :: w(6, fa:fb)
 integer :: f

 do f = fa, fb
    if (modulo(f, 2) == 0) then
       c0(f) = f / 2
       n(f) = 1
       w(:, f) = [1._dp, 0._dp, 0._dp, 0._dp, 0._dp, 0._dp]
    else
       c0(f) = floor_div(f - 1, 2) - 2
       n(f) = 6
       w(:, f) = wmid
    endif
 enddo

end subroutine line_weights

!----------------------------------------------------------------
!+
!  Fill the ghost cells of all blocks of level l at time t (the interior
!  of each block must hold the state at time t)
!+
!----------------------------------------------------------------
subroutine amr_fill_level(g, l, t)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 real(dp), intent(in) :: t
 real(dp) :: t0
 integer :: id

 t0 = omp_get_wtime()
 if (l == 0) then
    call g%blk(0)%fill_ghosts()
 else
    !$omp parallel do default(shared) private(id) schedule(dynamic)
    do id = g%first(l), g%last(l)
       call fill_block_ghosts(g, id, t)
    enddo
    !$omp end parallel do
 endif
 call add_time(itime_fill, t0)

end subroutine amr_fill_level

!----------------------------------------------------------------
!+
!  Fill the ghosts of every level at its current time
!+
!----------------------------------------------------------------
subroutine amr_fill_all(g)
 type(amr_grid), intent(inout) :: g
 integer :: l

 do l = 0, g%nlev - 1
    call amr_fill_level(g, l, g%t(l))
 enddo

end subroutine amr_fill_all

!----------------------------------------------------------------
!+
!  Ghost cells of one block: each of the 26 ghost regions is copied
!  from the same-level neighbour on that side, or, where there is no
!  neighbour, prolongated from the parent level (once, on the bounding
!  box of the regions without a neighbour)
!+
!----------------------------------------------------------------
subroutine fill_block_ghosts(g, id, t)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: id
 real(dp), intent(in) :: t
 real(dp), allocatable :: patch(:,:,:,:), fine(:,:,:,:)
 integer :: nb, ng, d(3), nid, a(3), b(3), plo(3), phi(3), lo(3), hi(3), base(3), glo(3), ir

 nb = g%nb
 ng = g%nghost
 base = g%blk(id)%c * nb
 ! lower bounds of the block arrays, which include the ghosts
 glo = 1 - ng
 plo = huge(1)
 phi = -huge(1)
 do ir = 0, 26
    call ghost_region(ir, nb, ng, d, a, b)
    if (all(d == 0)) cycle
    nid = g%blk(id)%nbr(d(1), d(2), d(3))
    if (nid >= 0) then
       call copy_region(g%blk(nid)%u, glo, g%blk(id)%u, glo, a, b, d*nb)
    else
       plo = min(plo, a)
       phi = max(phi, b)
    endif
 enddo
 if (any(phi < plo)) return

 ! local index i is global node base + i - 1 of the block's level
 call patch_range(base + plo - 1, base + phi - 1, lo, hi)
 allocate(patch(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), g%nvar))
 allocate(fine(plo(1):phi(1), plo(2):phi(2), plo(3):phi(3), g%nvar))
 call coarse_patch(g, g%blk(id)%level - 1, lo, hi, t, patch)
 call prolong_box(base + plo - 1, base + phi - 1, lo, patch, fine)
 do ir = 0, 26
    call ghost_region(ir, nb, ng, d, a, b)
    if (all(d == 0)) cycle
    if (g%blk(id)%nbr(d(1), d(2), d(3)) >= 0) cycle
    call copy_region(fine, plo, g%blk(id)%u, glo, a, b, [0, 0, 0])
 enddo

end subroutine fill_block_ghosts

!----------------------------------------------------------------
!+
!  dst(i,j,k,:) = src(i-s(1), j-s(2), k-s(3), :) over the index range
!  a..b of dst, the first three dimensions of src and dst starting at
!  slo and dlo
!+
!----------------------------------------------------------------
subroutine copy_region(src, slo, dst, dlo, a, b, s)
 integer, intent(in) :: slo(3), dlo(3), a(3), b(3), s(3)
 real(dp), intent(in) :: src(slo(1):, slo(2):, slo(3):, :)
 real(dp), intent(inout) :: dst(dlo(1):, dlo(2):, dlo(3):, :)
 integer :: i, j, k, iv

 ! node by node with the variables innermost, since the regions are only
 ! ng nodes wide in some directions
 do k = a(3), b(3)
    do j = a(2), b(2)
       do i = a(1), b(1)
          do iv = 1, size(dst, 4)
             dst(i, j, k, iv) = src(i-s(1), j-s(2), k-s(3), iv)
          enddo
       enddo
    enddo
 enddo

end subroutine copy_region

!----------------------------------------------------------------
!+
!  Side d (each component -1, 0, +1) of region ir = 0..26 of a block of
!  nb interior nodes and ng ghosts, and its local index range a..b:
!  1-ng..0 below the interior, 1..nb within it, nb+1..nb+ng above it
!+
!----------------------------------------------------------------
pure subroutine ghost_region(ir, nb, ng, d, a, b)
 integer, intent(in) :: ir, nb, ng
 integer, intent(out) :: d(3), a(3), b(3)

 d = [modulo(ir, 3), modulo(ir/3, 3), ir/9] - 1
 a = merge(1 - ng, merge(nb + 1, 1, d > 0), d < 0)
 b = merge(0, merge(nb + ng, nb, d > 0), d < 0)

end subroutine ghost_region

!----------------------------------------------------------------
!+
!  Interior of block id set by prolongation from its parent level at
!  time t (for blocks created by regridding)
!+
!----------------------------------------------------------------
subroutine prolong_block(g, id, t)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: id
 real(dp), intent(in) :: t
 real(dp), allocatable :: patch(:,:,:,:)
 integer :: nb, lo(3), hi(3), base(3)

 nb = g%nb
 base = g%blk(id)%c * nb
 call patch_range(base, base + nb - 1, lo, hi)
 allocate(patch(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), g%nvar))
 call coarse_patch(g, g%blk(id)%level - 1, lo, hi, t, patch)
 call prolong_box(base, base + nb - 1, lo, patch, g%blk(id)%u(1:nb, 1:nb, 1:nb, :))

end subroutine prolong_block

!----------------------------------------------------------------
!+
!  Inject the values of level l into the coincident nodes of level l-1
!+
!----------------------------------------------------------------
subroutine amr_restrict(g, l)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 integer :: id, pid, i, j, k, off(3), half
 real(dp) :: t0

 t0 = omp_get_wtime()
 half = g%nb / 2
 !$omp parallel do default(shared) private(id, pid, i, j, k, off) schedule(dynamic)
 do id = g%first(l), g%last(l)
    pid = g%blk(id)%parent
    ! local index of the coarse node at fine local index 1 within the parent
    off = modulo(g%blk(id)%c, 2) * half
    if (l == 1) off = off + ishft(g%blk(id)%c, -1) * g%nb
    do k = 1, half
       do j = 1, half
          do i = 1, half
             g%blk(pid)%u(off(1)+i, off(2)+j, off(3)+k, :) = g%blk(id)%u(2*i-1, 2*j-1, 2*k-1, :)
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 call add_time(itime_restrict, t0)

end subroutine amr_restrict

!----------------------------------------------------------------
!+
!  Add the wall-clock time elapsed since t0 to timer i
!+
!----------------------------------------------------------------
subroutine add_time(i, t0)
 integer, intent(in) :: i
 real(dp), intent(in) :: t0

 amr_timers(i) = amr_timers(i) + (omp_get_wtime() - t0)

end subroutine add_time

!----------------------------------------------------------------
!+
!  One RK4 step of size g%dt(l) on all blocks of level l, with the ghost
!  cells filled at every stage, and the optional projection post applied
!  to every stage state before its ghosts are filled
!+
!----------------------------------------------------------------
subroutine rk4_level(g, l, rhs, post)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 procedure(amr_rhs_func) :: rhs
 procedure(amr_post_func), optional :: post
 real(dp), parameter :: cstage(4) = [0._dp, 0.5_dp, 0.5_dp, 1._dp]
 real(dp) :: dt, t0, tw
 integer :: id, s, nx, ny, nz

 dt = g%dt(l)
 t0 = g%t(l)
 g%t0(l) = t0
 !$omp parallel do default(shared) private(id, nx, ny, nz) schedule(dynamic)
 do id = g%first(l), g%last(l)
    nx = g%blk(id)%nx
    ny = g%blk(id)%ny
    nz = g%blk(id)%nz
    g%blk(id)%u0 = g%blk(id)%u(1:nx, 1:ny, 1:nz, :)
 enddo
 !$omp end parallel do
 do s = 1, 4
    if (s > 1) then
       call set_stage(g, l, cstage(s)*dt, s-1)
       if (present(post)) call post_level(g, l, post)
    endif
    call amr_fill_level(g, l, t0 + cstage(s)*dt)
    tw = omp_get_wtime()
    if (l == 0) then
       ! the root mesh: parallel loops within the right-hand side
       call block_rhs(g%blk(0), t0 + cstage(s)*dt, s, rhs)
    else
       ! blocks in parallel, each with its own matter source
       !$omp parallel do default(shared) private(id) schedule(dynamic)
       do id = g%first(l), g%last(l)
          call set_block_source(.true.)
          call block_rhs(g%blk(id), t0 + cstage(s)*dt, s, rhs)
          call set_block_source(.false.)
       enddo
       !$omp end parallel do
    endif
    call add_time(itime_rhs, tw)
 enddo
 call set_stage(g, l, dt, 0)
 if (present(post)) call post_level(g, l, post)
 g%t(l) = t0 + dt
 call amr_fill_level(g, l, g%t(l))

end subroutine rk4_level

!----------------------------------------------------------------
!+
!  Apply the projection post to every block of level l
!+
!----------------------------------------------------------------
subroutine post_level(g, l, post)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 procedure(amr_post_func) :: post
 real(dp) :: t0
 integer :: id

 t0 = omp_get_wtime()
 !$omp parallel do default(shared) private(id) schedule(dynamic)
 do id = g%first(l), g%last(l)
    call post(g%blk(id))
 enddo
 !$omp end parallel do
 call add_time(itime_post, t0)

end subroutine post_level

!----------------------------------------------------------------
!+
!  Stage derivative k_s of one block at time t
!+
!----------------------------------------------------------------
subroutine block_rhs(b, t, s, rhs)
 type(amr_block), intent(inout) :: b
 real(dp), intent(in) :: t
 integer, intent(in) :: s
 procedure(amr_rhs_func) :: rhs

 if (.not. allocated(b%dudt)) allocate(b%dudt, mold=b%u)
 call rhs(b, t, b%u, b%dudt)
 b%k(:,:,:,:,s) = b%dudt(1:b%nx, 1:b%ny, 1:b%nz, :)

end subroutine block_rhs

!----------------------------------------------------------------
!+
!  Interior state u = u0 + h k_s on level l, or for s = 0 the RK4
!  update u = u0 + (h/6)(k1 + 2 k2 + 2 k3 + k4)
!+
!----------------------------------------------------------------
subroutine set_stage(g, l, h, s)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l, s
 real(dp), intent(in) :: h
 integer :: id, nx, ny, nz

 !$omp parallel do default(shared) private(id, nx, ny, nz) schedule(dynamic)
 do id = g%first(l), g%last(l)
    associate(b => g%blk(id))
       nx = b%nx
       ny = b%ny
       nz = b%nz
       if (s == 0) then
          b%u(1:nx, 1:ny, 1:nz, :) = b%u0 + (h/6._dp)*(b%k(:,:,:,:,1) + 2._dp*b%k(:,:,:,:,2) &
                                     + 2._dp*b%k(:,:,:,:,3) + b%k(:,:,:,:,4))
       else
          b%u(1:nx, 1:ny, 1:nz, :) = b%u0 + h*b%k(:,:,:,:,s)
       endif
    end associate
 enddo
 !$omp end parallel do

end subroutine set_stage

!----------------------------------------------------------------
!+
!  Advance the whole hierarchy by one root step dt (Berger-Oliger:
!  each level steps, then its child level takes nsub steps and is
!  restricted onto it), with the optional projection post after each stage
!+
!----------------------------------------------------------------
subroutine amr_advance(g, dt, rhs, post)
 type(amr_grid), intent(inout) :: g
 real(dp), intent(in) :: dt
 procedure(amr_rhs_func) :: rhs
 procedure(amr_post_func), optional :: post

 g%dt(0) = dt
 call advance_level(g, 0, rhs, post)

end subroutine amr_advance

!----------------------------------------------------------------
!+
!  One step of level l followed by nsub steps of each finer level
!+
!----------------------------------------------------------------
recursive subroutine advance_level(g, l, rhs, post)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 procedure(amr_rhs_func) :: rhs
 procedure(amr_post_func), optional :: post
 integer :: isub

 call rk4_level(g, l, rhs, post)
 if (l + 1 < g%nlev) then
    do isub = 1, g%nsub
       g%dt(l+1) = g%dt(l) / g%nsub
       call advance_level(g, l+1, rhs, post)
    enddo
    call amr_restrict(g, l+1)
    call amr_fill_level(g, l, g%t(l))
 endif

end subroutine advance_level

!----------------------------------------------------------------
!+
!  Index ranges of the nodes of level l held by block id that are not
!  covered by a finer level: mask(i,j,k) is true for those nodes
!+
!----------------------------------------------------------------
subroutine amr_covered(g, id, mask)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: id
 logical, intent(out) :: mask(:,:,:)
 integer :: l, ci, cj, ck, c(3), lo(3), cid

 mask = .true.
 l = g%blk(id)%level
 if (l + 1 >= g%nlev) return
 ! the children of the root blocks (l = 0) or of the block (l >= 1)
 do ck = 0, size(mask, 3) / g%nb * 2 - 1
    do cj = 0, size(mask, 2) / g%nb * 2 - 1
       do ci = 0, size(mask, 1) / g%nb * 2 - 1
          c = [ci, cj, ck]
          if (l == 0) then
             cid = g%map1(c(1), c(2), c(3))
          else
             cid = g%blk(id)%child(octant(c))
          endif
          if (cid < 0) cycle
          lo = c * (g%nb / 2)
          mask(lo(1)+1:lo(1)+g%nb/2, lo(2)+1:lo(2)+g%nb/2, lo(3)+1:lo(3)+g%nb/2) = .false.
       enddo
    enddo
 enddo

end subroutine amr_covered

!----------------------------------------------------------------
!+
!  Number of blocks and nodes on each level, for reporting
!+
!----------------------------------------------------------------
subroutine amr_block_ranges(g, nblocks)
 type(amr_grid), intent(in) :: g
 integer, intent(out) :: nblocks(0:amr_maxlev)

 nblocks = 0
 nblocks(0) = 1
 nblocks(1:g%nlev-1) = g%last(1:g%nlev-1) - g%first(1:g%nlev-1) + 1

end subroutine amr_block_ranges

!----------------------------------------------------------------
!+
!  Pack block coordinates into a sortable key
!+
!----------------------------------------------------------------
pure integer(kind=8) function pack_key(c)
 integer, intent(in) :: c(3)

 pack_key = (int(c(1), 8) * 2_8**21 + int(c(2), 8)) * 2_8**21 + int(c(3), 8)

end function pack_key

!----------------------------------------------------------------
!+
!  Block coordinates from a packed key
!+
!----------------------------------------------------------------
pure function unpack_key(key) result(c)
 integer(kind=8), intent(in) :: key
 integer :: c(3)

 c(3) = int(modulo(key, 2_8**21))
 c(2) = int(modulo(key / 2_8**21, 2_8**21))
 c(1) = int(key / 2_8**42)

end function unpack_key

!----------------------------------------------------------------
!+
!  Append a key to a growable list
!+
!----------------------------------------------------------------
subroutine push_key(list, n, key)
 integer(kind=8), allocatable, intent(inout) :: list(:)
 integer, intent(inout) :: n
 integer(kind=8), intent(in) :: key
 integer(kind=8), allocatable :: tmp(:)

 if (.not. allocated(list)) allocate(list(64))
 if (n >= size(list)) then
    allocate(tmp(2*size(list)))
    tmp(1:n) = list(1:n)
    call move_alloc(tmp, list)
 endif
 n = n + 1
 list(n) = key

end subroutine push_key

!----------------------------------------------------------------
!+
!  Sort a list of keys (heap sort) and remove duplicates
!+
!----------------------------------------------------------------
subroutine sort_unique(list, n)
 integer(kind=8), intent(inout) :: list(:)
 integer, intent(inout) :: n
 integer(kind=8) :: tmp
 integer :: i, m

 do i = n/2, 1, -1
    call sift_down(list, i, n)
 enddo
 do i = n, 2, -1
    tmp = list(1)
    list(1) = list(i)
    list(i) = tmp
    call sift_down(list, 1, i-1)
 enddo
 m = min(n, 1)
 do i = 2, n
    if (list(i) /= list(m)) then
       m = m + 1
       list(m) = list(i)
    endif
 enddo
 n = m

end subroutine sort_unique

!----------------------------------------------------------------
!+
!  Restore the heap order below position start (for sort_unique)
!+
!----------------------------------------------------------------
subroutine sift_down(a, start, n)
 integer(kind=8), intent(inout) :: a(:)
 integer, intent(in) :: start, n
 integer(kind=8) :: tmp
 integer :: root, child

 root = start
 do while (2*root <= n)
    child = 2*root
    if (child < n) then
       if (a(child+1) > a(child)) child = child + 1
    endif
    if (a(root) >= a(child)) return
    tmp = a(root)
    a(root) = a(child)
    a(child) = tmp
    root = child
 enddo

end subroutine sift_down

!----------------------------------------------------------------
!+
!  True if block coordinates c at level l may be refined: a block next
!  to a non-periodic boundary may not, with a margin that doubles with
!  each level so that the proper nesting closure stays inside the domain
!+
!----------------------------------------------------------------
logical function refinable(g, l, c)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l, c(3)
 integer :: d, m, nl

 refinable = .true.
 m = 2**(l+1) - 1
 do d = 1, 3
    if (g%periodic(d)) cycle
    nl = g%nroot(d) * 2**l
    if (c(d) < m .or. c(d) > nl - 1 - m) refinable = .false.
 enddo

end function refinable

!----------------------------------------------------------------
!+
!  Rebuild the hierarchy (all levels at the same time) from refinement
!  flags: the tagger for each existing block region of levels below
!  maxlevel, and optionally points xpt(3,npt) of radius rpt that need
!  refinement to level lpt. Proper nesting is enforced. Existing blocks
!  keep their data; new ones are prolongated from their parent level.
!  changed is true if the set of blocks changed
!+
!----------------------------------------------------------------
subroutine amr_regrid(g, tagger, changed, xpt, rpt, lpt)
 type(amr_grid), intent(inout) :: g
 procedure(amr_tag_func) :: tagger
 logical, intent(out) :: changed
 real(dp), intent(in), optional :: xpt(:,:), rpt(:)
 integer, intent(in), optional :: lpt(:)
 type(amr_grid) :: gnew
 type(list_t) :: flags(0:amr_maxlev)
 integer :: l, id, ci, cj, ck, c(3), off(3)
 logical :: refine

 ! flags from the tagger on the existing levels
 do l = 0, min(g%nlev - 1, g%maxlevel - 1)
    if (l == 0) then
       do ck = 0, g%nroot(3) - 1
          do cj = 0, g%nroot(2) - 1
             do ci = 0, g%nroot(1) - 1
                c = [ci, cj, ck]
                off = c * g%nb
                call tagger(g, 0, c, 0, off, refine)
                if (refine) call add_flag(g, flags(0), 0, c)
             enddo
          enddo
       enddo
    else
       do id = g%first(l), g%last(l)
          off = 0
          call tagger(g, l, g%blk(id)%c, id, off, refine)
          if (refine) call add_flag(g, flags(l), l, g%blk(id)%c)
       enddo
    endif
 enddo
 if (present(xpt)) call flag_points(g, flags, xpt, rpt, lpt)
 call close_flags(g, flags)
 call build_grid(g, flags, gnew, changed)
 call move_grid(gnew, g)
 call amr_fill_all(g)

end subroutine amr_regrid

!----------------------------------------------------------------
!+
!  Rebuild the refined blocks as the list of nblk blocks at levels
!  lev(nblk) and block coordinates c(3,nblk) (e.g. read from a dump).
!  Since blocks come as all 8 children of a refined position, the list
!  fixes the refined positions; the data of the new blocks are
!  prolongated from their parents, to be overwritten by the caller
!+
!----------------------------------------------------------------
subroutine amr_build_from_blocks(g, lev, c, ierr)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: lev(:), c(:,:)
 integer, intent(out) :: ierr
 type(amr_grid) :: gnew
 type(list_t) :: flags(0:amr_maxlev)
 integer :: i, l
 logical :: changed

 ierr = 0
 if (any(lev < 1) .or. any(lev > g%maxlevel)) then
    ierr = 1
    return
 endif
 do i = 1, size(lev)
    call push_key(flags(lev(i)-1)%key, flags(lev(i)-1)%n, pack_key(ishft(c(:, i), -1)))
 enddo
 do l = 0, g%maxlevel - 1
    if (flags(l)%n > 0) call sort_unique(flags(l)%key, flags(l)%n)
 enddo
 call build_grid(g, flags, gnew, changed)
 call move_grid(gnew, g)
 if (g%nblk /= size(lev)) ierr = 2

end subroutine amr_build_from_blocks

!----------------------------------------------------------------
!+
!  Add a refinement flag if the position may be refined
!+
!----------------------------------------------------------------
subroutine add_flag(g, f, l, c)
 type(amr_grid), intent(in) :: g
 type(list_t), intent(inout) :: f
 integer, intent(in) :: l, c(3)

 if (refinable(g, l, c)) call push_key(f%key, f%n, pack_key(c))

end subroutine add_flag

!----------------------------------------------------------------
!+
!  Flags for the block positions at every level below lpt overlapped by
!  the sphere of radius rpt about each point
!+
!----------------------------------------------------------------
subroutine flag_points(g, flags, xpt, rpt, lpt)
 type(amr_grid), intent(in) :: g
 type(list_t), intent(inout) :: flags(0:)
 real(dp), intent(in) :: xpt(:,:), rpt(:)
 integer, intent(in) :: lpt(:)
 integer :: ip, l, ci, cj, ck, clo(3), chi(3), c(3)
 real(dp) :: size_l(3)
 logical :: inside

 do ip = 1, size(xpt, 2)
    do l = 0, min(lpt(ip), g%maxlevel) - 1
       size_l = g%nb * amr_dx(g, l)
       clo = floor((xpt(:, ip) - rpt(ip) - g%origin) / size_l)
       chi = floor((xpt(:, ip) + rpt(ip) - g%origin) / size_l)
       do ck = clo(3), chi(3)
          do cj = clo(2), chi(2)
             do ci = clo(1), chi(1)
                c = [ci, cj, ck]
                call wrap_block(g, l, c, inside)
                if (inside) call add_flag(g, flags(l), l, c)
             enddo
          enddo
       enddo
    enddo
 enddo

end subroutine flag_points

!----------------------------------------------------------------
!+
!  Proper nesting: a flagged position at level l needs its parent and
!  the parents of its 26 neighbours flagged at level l-1, so that its
!  children's ghost and interpolation stencils lie inside level l
!+
!----------------------------------------------------------------
subroutine close_flags(g, flags)
 type(amr_grid), intent(in) :: g
 type(list_t), intent(inout) :: flags(0:)
 integer :: l, i, di, dj, dk, c(3), cn(3)
 logical :: inside

 do l = g%maxlevel - 1, 0, -1
    if (flags(l)%n > 0) call sort_unique(flags(l)%key, flags(l)%n)
    if (l == 0) exit
    do i = 1, flags(l)%n
       c = unpack_key(flags(l)%key(i))
       do dk = -1, 1
          do dj = -1, 1
             do di = -1, 1
                cn = c + [di, dj, dk]
                call wrap_block(g, l, cn, inside)
                if (inside) call push_key(flags(l-1)%key, flags(l-1)%n, pack_key(ishft(cn, -1)))
             enddo
          enddo
       enddo
    enddo
 enddo

end subroutine close_flags

!----------------------------------------------------------------
!+
!  New hierarchy with the children of the flagged positions as blocks;
!  data copied from the old hierarchy or prolongated
!+
!----------------------------------------------------------------
subroutine build_grid(g, flags, gnew, changed)
 type(amr_grid), intent(inout) :: g
 type(list_t), intent(in) :: flags(0:)
 type(amr_grid), intent(out) :: gnew
 logical, intent(out) :: changed
 integer :: l, nblk, i, oct, id, oldid, c(3), pc(3), nb, di, dj, dk
 real(dp) :: dxl(3)
 real(dp), allocatable :: uroot(:,:,:,:)

 nb = g%nb
 ! copy the settings and the root
 gnew%nb = nb
 gnew%nsub = g%nsub
 gnew%maxlevel = g%maxlevel
 gnew%nvar = g%nvar
 gnew%nghost = g%nghost
 gnew%n0 = g%n0
 gnew%nroot = g%nroot
 gnew%periodic = g%periodic
 gnew%origin = g%origin
 gnew%dx0 = g%dx0
 gnew%t = g%t(0)
 gnew%t0 = g%t(0)
 gnew%dt = 0._dp
 nblk = 0
 gnew%nlev = 1
 do l = 0, g%maxlevel - 1
    if (flags(l)%n > 0) gnew%nlev = l + 2
    nblk = nblk + 8*flags(l)%n
 enddo
 allocate(gnew%blk(0:nblk))
 ! the root mesh is moved, not copied
 call move_alloc(g%blk(0)%u, uroot)
 gnew%blk(0)%cartesian_mesh = g%blk(0)%cartesian_mesh
 call move_alloc(uroot, gnew%blk(0)%u)
 gnew%blk(0)%level = 0
 call move_alloc(g%blk(0)%u0, gnew%blk(0)%u0)
 call move_alloc(g%blk(0)%k, gnew%blk(0)%k)
 call move_alloc(g%blk(0)%dudt, gnew%blk(0)%dudt)
 allocate(gnew%map1, mold=g%map1)
 gnew%map1 = -1
 gnew%first = 1
 gnew%last = 0
 gnew%first(0) = 0
 gnew%last(0) = 0

 ! structure, level by level, with the children of each flagged position
 id = 0
 do l = 1, gnew%nlev - 1
    gnew%first(l) = id + 1
    dxl = amr_dx(g, l)
    do i = 1, flags(l-1)%n
       pc = unpack_key(flags(l-1)%key(i))
       do oct = 0, 7
          id = id + 1
          c = 2*pc + [modulo(oct, 2), modulo(oct/2, 2), oct/4]
          associate(b => gnew%blk(id))
             call mesh_cartesian_init(b, nx=nb, ny=nb, nz=nb, nghost=g%nghost, nvar=g%nvar, &
                  dx=dxl(1), dy=dxl(2), dz=dxl(3), x0=g%origin(1) + c(1)*nb*dxl(1), &
                  y0=g%origin(2) + c(2)*nb*dxl(2), z0=g%origin(3) + c(3)*nb*dxl(3))
             b%id = id
             b%level = l
             b%c = c
             if (l == 1) then
                b%parent = 0
                gnew%map1(c(1), c(2), c(3)) = id
             else
                b%parent = amr_find(gnew, l-1, pc)
                gnew%blk(b%parent)%child(oct) = id
             endif
          end associate
       enddo
    enddo
    gnew%last(l) = id
 enddo
 gnew%nblk = id

 ! neighbours, then data: copied if the block existed, else prolongated
 changed = (gnew%nblk /= g%nblk)
 do l = 1, gnew%nlev - 1
    do id = gnew%first(l), gnew%last(l)
       associate(b => gnew%blk(id))
          do dk = -1, 1
             do dj = -1, 1
                do di = -1, 1
                   b%nbr(di, dj, dk) = amr_find(gnew, l, b%c + [di, dj, dk])
                enddo
             enddo
          enddo
          call alloc_block_storage(b)
          oldid = -1
          if (l < g%nlev) oldid = amr_find(g, l, b%c)
          if (oldid > 0) then
             b%u = g%blk(oldid)%u
          else
             changed = .true.
          endif
       end associate
    enddo
    do id = gnew%first(l), gnew%last(l)
       oldid = -1
       if (l < g%nlev) oldid = amr_find(g, l, gnew%blk(id)%c)
       if (oldid <= 0) call prolong_block(gnew, id, gnew%t(l))
    enddo
 enddo

end subroutine build_grid

!----------------------------------------------------------------
!+
!  Move a hierarchy into another (deallocating the target first)
!+
!----------------------------------------------------------------
subroutine move_grid(from, to)
 type(amr_grid), intent(inout) :: from
 type(amr_grid), intent(inout) :: to

 call amr_destroy(to)
 to%nb = from%nb
 to%nsub = from%nsub
 to%maxlevel = from%maxlevel
 to%nlev = from%nlev
 to%nvar = from%nvar
 to%nghost = from%nghost
 to%n0 = from%n0
 to%nroot = from%nroot
 to%periodic = from%periodic
 to%origin = from%origin
 to%dx0 = from%dx0
 to%nblk = from%nblk
 to%first = from%first
 to%last = from%last
 to%t = from%t
 to%t0 = from%t0
 to%dt = from%dt
 call move_alloc(from%blk, to%blk)
 call move_alloc(from%map1, to%map1)

end subroutine move_grid

end module amr_hierarchy
