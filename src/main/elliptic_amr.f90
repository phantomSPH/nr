!--------------------------------------------------------------------------!
! NR code — multigrid elliptic solver on the adaptive mesh hierarchy
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module elliptic_amr
!
! Solves the linear equation
!
!   Laplacian(u) - c u = f ,   c >= 0 ,
!
! on every level of a block-structured hierarchy (amr_hierarchy), with
! second- or fourth-order centred differences, by multigrid V-cycles in
! full-approximation form. The levels of the hierarchy are the fine
! levels of the multigrid; below the root mesh come uniform meshes each
! of twice the spacing of the one above, on which the operator is of
! second order. On each level the solution is smoothed by red-black
! Gauss-Seidel sweeps. Where a level is covered by a finer one its
! right-hand side is replaced by
!
!   f_c = L_c(R u_f) + R (f_f - L_f u_f) ,
!
! with R u_f the fine solution at the coincident nodes and the residual
! restricted by full weighting, so that the coarse solution agrees with
! the fine one where they overlap and the fine level sets the accuracy
! there. The change of the coarse solution is then added to the fine one
! by trilinear interpolation. Ghost nodes of refined blocks at a
! coarse-fine boundary are interpolated from the parent level (by the
! hierarchy), which is the boundary condition of the fine level.
!
! Outer boundary of the root mesh, by ghost nodes:
!   ell_periodic - periodic; with c = 0 the caller must supply f of zero
!                  mean, and u is returned with zero mean on the root;
!   ell_falloff  - u -> uinf + A/r^power about the point centre: each
!                  ghost node takes the value of the nearest interior
!                  node scaled by the ratio of their radii, which is
!                  that condition on the face half a spacing outside
!                  the outermost nodes;
!   ell_fixed    - the ghost nodes of the root hold values set by the
!                  caller.
!
! The caller owns the hierarchy, which must have at least ell_nvar
! variables per node; variables ell_u, ell_rhs and ell_coef hold u, f
! and c, and the others up to ell_nvar are work space. Nonlinear
! equations are solved by Newton iterations about this solver.
!
! :References: Brandt (1977), Math. Comp. 31, 333;
!              Trottenberg, Oosterlee & Schueller (2001), Multigrid, ch. 9
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, amr_hierarchy
!
 use kinds, only: dp
 use amr_hierarchy, only: amr_grid, amr_fill_level, amr_covered
 implicit none

 ! variables of the hierarchy used by the solver
 integer, parameter, public :: ell_u = 1, ell_rhs = 2, ell_coef = 3, ell_nvar = 6
 ! right-hand side in use on a level, residual, and the solution before
 ! the coarse-grid correction
 integer, parameter :: ifas = 4, iwork = 5, iold = 6

 integer, parameter, public :: ell_periodic = 1, ell_falloff = 2, ell_fixed = 3

 ! ghost layers of the meshes below the root
 integer, parameter :: ngsub = 2

 !--a uniform mesh below the root: node i at origin + (i-1) dx, at the
 !  centre of the cube of 8 nodes 2i-1, 2i of the mesh above
 type :: sub_level
  integer :: n(3) = 0
  real(dp) :: dx(3) = 0._dp, origin(3) = 0._dp
  real(dp), allocatable :: a(:,:,:,:)
 end type sub_level

 type, public :: elliptic_t
  integer :: order = 4            ! order of the differences on the hierarchy (2 or 4)
  integer :: bc = ell_falloff     ! outer boundary condition
  real(dp) :: power = 1._dp       ! fall-off u - uinf ~ 1/r^power
  real(dp) :: uinf = 0._dp
  real(dp) :: centre(3) = 0._dp
  integer :: npre = 2, npost = 2  ! smoothing sweeps before and after the coarse correction
  integer :: nbottom = 600        ! sweeps on the coarsest mesh
  integer :: nsub = 0
  type(sub_level), allocatable :: sub(:)
 end type elliptic_t

 public :: elliptic_solve, elliptic_residual

 private

contains

!-----------------------------------------------------------------------
!+
!  Solve Laplacian(u) - c u = f on the hierarchy g, starting from the u
!  it holds, by at most maxcycle V-cycles, until the largest residual
!  (on the nodes not covered by a finer level) has fallen by the factor
!  tol or below the absolute value tolabs (if present). On exit ncycle
!  is the number of cycles taken, res the largest residual and
!  ierr /= 0 if the tolerance was not met; verbose prints the residual
!  after each cycle
!+
!-----------------------------------------------------------------------
subroutine elliptic_solve(e, g, tol, maxcycle, ncycle, res, ierr, tolabs, verbose)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(inout) :: g
 real(dp), intent(in) :: tol
 integer, intent(in) :: maxcycle
 integer, intent(out) :: ncycle, ierr
 real(dp), intent(out) :: res
 real(dp), intent(in), optional :: tolabs
 logical, intent(in), optional :: verbose
 real(dp) :: res0, floor_res, resold
 logical :: talk

 ierr = 0
 floor_res = 0._dp
 if (present(tolabs)) floor_res = tolabs
 talk = .false.
 if (present(verbose)) talk = verbose
 call setup_sub_levels(e, g)
 res0 = elliptic_residual(e, g)
 res = res0
 do ncycle = 0, maxcycle - 1
    if (res <= max(tol*res0, floor_res)) return
    resold = res
    call vcycle(e, g)
    if (e%bc == ell_periodic) call remove_mean(g)
    res = elliptic_residual(e, g)
    if (talk) write(*,'(a,i3,a,es10.3,a,f6.3)') ' elliptic: cycle ', ncycle + 1, ' residual ', res, ' factor ', res/resold
 enddo
 if (res > max(tol*res0, floor_res)) ierr = 1

end subroutine elliptic_solve

!-----------------------------------------------------------------------
!+
!  Largest |f - Laplacian(u) + c u| over the nodes of the hierarchy
!  that are not covered by a finer level
!+
!-----------------------------------------------------------------------
real(dp) function elliptic_residual(e, g) result(res)
 type(elliptic_t), intent(in) :: e
 type(amr_grid), intent(inout) :: g
 logical, allocatable :: mask(:,:,:)
 integer :: l, id, n(3)

 res = 0._dp
 ! the coarse levels take the solution of the finer ones where covered
 do l = g%nlev - 1, 1, -1
    call inject_level(g, l)
 enddo
 do l = 0, g%nlev - 1
    call fill_u(e, g, l)
    do id = g%first(l), g%last(l)
       associate(b => g%blk(id))
          n = [b%nx, b%ny, b%nz]
          b%u(1:n(1), 1:n(2), 1:n(3), ifas) = b%u(1:n(1), 1:n(2), 1:n(3), ell_rhs)
          call k_residual(e%order, n, lbound(b%u, 1), level_dx(g, l), b%u)
          allocate(mask(n(1), n(2), n(3)))
          call amr_covered(g, id, mask)
          res = max(res, maxval(abs(b%u(1:n(1), 1:n(2), 1:n(3), iwork)), mask=mask))
          deallocate(mask)
       end associate
    enddo
 enddo

end function elliptic_residual

!-----------------------------------------------------------------------
!+
!  Grid spacing of level l
!+
!-----------------------------------------------------------------------
pure function level_dx(g, l) result(dx)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l
 real(dp) :: dx(3)

 dx = g%dx0/2._dp**l

end function level_dx

!-----------------------------------------------------------------------
!+
!  Allocate the meshes below the root (halving the number of nodes
!  while it stays even and at least 4) and give them the coefficient
!  c, and the fixed boundary values if any, of the root
!+
!-----------------------------------------------------------------------
subroutine setup_sub_levels(e, g)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(in) :: g
 integer :: n(3), s, nsub, lof0

 n = g%n0
 lof0 = lbound(g%blk(0)%u, 1)
 nsub = 0
 do while (all(mod(n, 2) == 0) .and. all(n/2 >= 4))
    n = n/2
    nsub = nsub + 1
 enddo
 if (allocated(e%sub)) then
    if (size(e%sub) /= nsub) deallocate(e%sub)
 endif
 if (.not. allocated(e%sub)) allocate(e%sub(nsub))
 e%nsub = nsub
 do s = 1, nsub
    associate(sb => e%sub(s))
       sb%n = g%n0/2**s
       sb%dx = g%dx0*2._dp**s
       sb%origin = g%origin + 0.5_dp*(sb%dx - g%dx0)
       if (allocated(sb%a)) then
          if (any(shape(sb%a) /= [sb%n + 2*ngsub, ell_nvar])) deallocate(sb%a)
       endif
       if (.not. allocated(sb%a)) then
          allocate(sb%a(1-ngsub:sb%n(1)+ngsub, 1-ngsub:sb%n(2)+ngsub, 1-ngsub:sb%n(3)+ngsub, ell_nvar))
          sb%a = 0._dp
       endif
       if (s == 1) then
          call k_average(sb%n, lof0, g%blk(0)%u, 1-ngsub, sb%a, ell_coef)
       else
          call k_average(sb%n, 1-ngsub, e%sub(s-1)%a, 1-ngsub, sb%a, ell_coef)
       endif
       if (e%bc == ell_fixed) call fixed_values(sb%n, 2**s, sb%dx, [g%blk(0)%nx, g%blk(0)%ny, g%blk(0)%nz], &
                                                lof0, g%blk(0)%u, sb%a)
    end associate
 enddo

end subroutine setup_sub_levels

!-----------------------------------------------------------------------
!+
!  Fixed boundary values on a mesh below the root, of nc nodes and
!  nstep times its spacing. The values ub are those of u on the
!  planes of the first ghost nodes of the root (of nf nodes), which
!  lie the fraction theta of a coarse spacing beyond the outermost
!  coarse nodes. Linear interpolation to the plane makes the coarse
!  ghost node [ub - (1 - theta) u1]/theta, with u1 the outermost
!  node: the ghost node holds ub/theta and the term in u1 is added
!  to the coefficient c of that node
!+
!-----------------------------------------------------------------------
pure subroutine fixed_values(nc, nstep, dxc, nf, lof, af, ac)
 integer, intent(in) :: nc(3), nstep, nf(3), lof
 real(dp), intent(in) :: dxc(3)
 real(dp), intent(in) :: af(lof:, lof:, lof:, :)
 real(dp), intent(inout) :: ac(1-ngsub:, 1-ngsub:, 1-ngsub:, :)
 integer :: i, j, k, d, jc(3), j0(3), j1(3), jb(3)
 real(dp) :: theta
 logical :: out(3)

 theta = 0.5_dp + 0.5_dp/nstep
 do k = 0, nc(3) + 1
    do j = 0, nc(2) + 1
       do i = 0, nc(1) + 1
          jc = [i, j, k]
          out = (jc < 1 .or. jc > nc)
          ! the ghost nodes next to one face, which are all that the
          ! second-order operator uses
          if (count(out) /= 1) cycle
          ! root nodes about the coarse node: two along each direction
          ! in the plane, and the ghost plane itself across it
          j0 = nstep*(jc - 1) + nstep/2
          j1 = j0 + 1
          where (out)
             j0 = merge(0, nf + 1, jc < 1)
             j1 = j0
          end where
          ac(i, j, k, ell_u) = sum(af(j0(1):j1(1), j0(2):j1(2), j0(3):j1(3), ell_u))/(4._dp*theta)
          d = findloc(out, .true., 1)
          jb = max(1, min(nc, jc))
          ac(jb(1), jb(2), jb(3), ell_coef) = ac(jb(1), jb(2), jb(3), ell_coef) + (1._dp - theta)/(theta*dxc(d)**2)
       enddo
    enddo
 enddo

end subroutine fixed_values

!-----------------------------------------------------------------------
!+
!  Subtract from u on every level its mean over the root mesh
!+
!-----------------------------------------------------------------------
subroutine remove_mean(g)
 type(amr_grid), intent(inout) :: g
 real(dp) :: mean
 integer :: id

 associate(b => g%blk(0))
    mean = sum(b%u(1:b%nx, 1:b%ny, 1:b%nz, ell_u))/(real(b%nx, dp)*b%ny*b%nz)
 end associate
 do id = 0, g%nblk
    g%blk(id)%u(:,:,:,ell_u) = g%blk(id)%u(:,:,:,ell_u) - mean
 enddo

end subroutine remove_mean

!-----------------------------------------------------------------------
!+
!  One V-cycle: from the finest level of the hierarchy down to the
!  coarsest mesh below the root and back
!+
!-----------------------------------------------------------------------
subroutine vcycle(e, g)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(inout) :: g
 integer :: l, s, id, lfine

 lfine = g%nlev - 1
 do id = g%first(lfine), g%last(lfine)
    g%blk(id)%u(:,:,:,ifas) = g%blk(id)%u(:,:,:,ell_rhs)
 enddo

 ! towards the coarse meshes
 do l = lfine, 1, -1
    call smooth_level(e, g, l, e%npre)
    call restrict_level(e, g, l)
 enddo
 if (e%nsub == 0) then
    call smooth_level(e, g, 0, e%nbottom)
 else
    call smooth_level(e, g, 0, e%npre)
    call restrict_root(e, g)
    do s = 1, e%nsub - 1
       call smooth_sub(e, g, s, e%npre)
       call restrict_sub(e, s)
    enddo
    call smooth_sub(e, g, e%nsub, e%nbottom)
    ! and back
    do s = e%nsub - 1, 1, -1
       call prolong_sub(e, s)
       call smooth_sub(e, g, s, e%npost)
    enddo
    call prolong_root(e, g)
    call smooth_level(e, g, 0, e%npost)
 endif
 do l = 1, lfine
    call prolong_level(e, g, l)
    call smooth_level(e, g, l, e%npost)
 enddo

end subroutine vcycle

!-----------------------------------------------------------------------
!+
!  Ghost nodes of u on level l of the hierarchy: the outer boundary
!  condition on the root; on refined levels, copies of neighbouring
!  blocks or interpolation from the parent level
!+
!-----------------------------------------------------------------------
subroutine fill_u(e, g, l)
 type(elliptic_t), intent(in) :: e
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l

 if (l == 0) then
    associate(b => g%blk(0))
       call fill_boundary(e, [b%nx, b%ny, b%nz], lbound(b%u, 1), g%dx0, g%origin, b%u, ell_u)
    end associate
 else
    call amr_fill_level(g, l, g%t(l))
 endif

end subroutine fill_u

!-----------------------------------------------------------------------
!+
!  Outer boundary condition on a uniform mesh of n nodes (node 1 at
!  origin) for variable iv of a, whose arrays start at index lo.
!  Fixed values are held by the ghost nodes and are left alone
!+
!-----------------------------------------------------------------------
subroutine fill_boundary(e, n, lo, dx, origin, a, iv)
 type(elliptic_t), intent(in) :: e
 integer, intent(in) :: n(3), lo, iv
 real(dp), intent(in) :: dx(3), origin(3)
 real(dp), intent(inout) :: a(lo:, lo:, lo:, :)
 integer :: i, j, k, ib(3), ig(3)
 real(dp) :: rb, rg

 if (e%bc == ell_fixed) return
 do k = lo, n(3) + 1 - lo
    do j = lo, n(2) + 1 - lo
       do i = lo, n(1) + 1 - lo
          ig = [i, j, k]
          if (all(ig >= 1 .and. ig <= n)) cycle
          if (e%bc == ell_periodic) then
             ib = modulo(ig - 1, n) + 1
             a(i, j, k, iv) = a(ib(1), ib(2), ib(3), iv)
          else
             ib = max(1, min(n, ig))
             rb = norm2(origin + (ib - 1)*dx - e%centre)
             rg = norm2(origin + (ig - 1)*dx - e%centre)
             a(i, j, k, iv) = e%uinf + (a(ib(1), ib(2), ib(3), iv) - e%uinf)*(rb/rg)**e%power
          endif
       enddo
    enddo
 enddo

end subroutine fill_boundary

!-----------------------------------------------------------------------
!+
!  First ghost layer of the residual of the blocks of level l: copied
!  from the neighbouring block. At a coarse-fine boundary, where the
!  ghost nodes are interpolated and have no residual, it repeats the
!  nearest interior node, so that the weights of the restriction of
!  the residual to the coarse nodes at the edge of the level add to 1
!+
!-----------------------------------------------------------------------
subroutine exchange_residual(g, l)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 integer :: id, nid, nb, i, j, k, d(3), s(3), lo

 nb = g%nb
 !$omp parallel do default(shared) private(id, nid, i, j, k, d, s, lo) schedule(dynamic)
 do id = g%first(l), g%last(l)
    lo = lbound(g%blk(id)%u, 1)
    do k = 0, nb + 1
       do j = 0, nb + 1
          do i = 0, nb + 1
             ! side of the block on which the node lies
             d = merge(-1, merge(1, 0, [i, j, k] > nb), [i, j, k] < 1)
             if (all(d == 0)) cycle
             nid = g%blk(id)%nbr(d(1), d(2), d(3))
             if (nid >= 0) then
                s = [i, j, k] - d*nb
                call copy_node(lbound(g%blk(nid)%u, 1), g%blk(nid)%u, s, lo, g%blk(id)%u, [i, j, k])
             else
                s = max(1, min(nb, [i, j, k]))
                call copy_node(lo, g%blk(id)%u, s, lo, g%blk(id)%u, [i, j, k])
             endif
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine exchange_residual

!-----------------------------------------------------------------------
!+
!  Residual at node jd of dst taken from node js of src
!+
!-----------------------------------------------------------------------
pure subroutine copy_node(slo, src, js, dlo, dst, jd)
 integer, intent(in) :: slo, dlo, js(3), jd(3)
 real(dp), intent(in) :: src(slo:, slo:, slo:, :)
 real(dp), intent(inout) :: dst(dlo:, dlo:, dlo:, :)

 dst(jd(1), jd(2), jd(3), iwork) = src(js(1), js(2), js(3), iwork)

end subroutine copy_node

!-----------------------------------------------------------------------
!+
!  nsweep red-black Gauss-Seidel sweeps on level l of the hierarchy,
!  the ghost nodes being refreshed before each colour
!+
!-----------------------------------------------------------------------
subroutine smooth_level(e, g, l, nsweep)
 type(elliptic_t), intent(in) :: e
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l, nsweep
 integer :: is, colour, id
 real(dp) :: dx(3)

 dx = level_dx(g, l)
 do is = 1, nsweep
    do colour = 0, 1
       call fill_u(e, g, l)
       !$omp parallel do default(shared) private(id) schedule(dynamic)
       do id = g%first(l), g%last(l)
          associate(b => g%blk(id))
             call k_sweep(e%order, [b%nx, b%ny, b%nz], lbound(b%u, 1), dx, b%u, colour)
          end associate
       enddo
       !$omp end parallel do
    enddo
 enddo

end subroutine smooth_level

!-----------------------------------------------------------------------
!+
!  The same on mesh s below the root
!+
!-----------------------------------------------------------------------
subroutine smooth_sub(e, g, s, nsweep)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: s, nsweep
 integer :: is, colour

 associate(sb => e%sub(s))
    do is = 1, nsweep
       do colour = 0, 1
          call fill_boundary(e, sb%n, 1-ngsub, sb%dx, sb%origin, sb%a, ell_u)
          call k_sweep(2, sb%n, 1-ngsub, sb%dx, sb%a, colour)
       enddo
    enddo
 end associate

end subroutine smooth_sub

!-----------------------------------------------------------------------
!+
!  Position of a refined block within its parent: the parent block and
!  the local index, less one, of the parent node that coincides with
!  node 1 of the block
!+
!-----------------------------------------------------------------------
pure subroutine parent_offset(g, id, pid, off)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: id
 integer, intent(out) :: pid, off(3)

 pid = g%blk(id)%parent
 off = modulo(g%blk(id)%c, 2)*(g%nb/2)
 if (g%blk(id)%level == 1) off = off + ishft(g%blk(id)%c, -1)*g%nb

end subroutine parent_offset

!-----------------------------------------------------------------------
!+
!  u of level l-1 at the nodes that coincide with nodes of level l
!+
!-----------------------------------------------------------------------
subroutine inject_level(g, l)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 integer :: id, pid, off(3)

 !$omp parallel do default(shared) private(id, pid, off) schedule(dynamic)
 do id = g%first(l), g%last(l)
    call parent_offset(g, id, pid, off)
    call k_inject([g%nb/2, g%nb/2, g%nb/2], off, 0, lbound(g%blk(id)%u, 1), g%blk(id)%u, &
                  lbound(g%blk(pid)%u, 1), g%blk(pid)%u, ell_u)
 enddo
 !$omp end parallel do

end subroutine inject_level

!-----------------------------------------------------------------------
!+
!  Give level l-1 the solution of level l where they overlap, and the
!  right-hand side that makes that solution satisfy its equations there
!+
!-----------------------------------------------------------------------
subroutine restrict_level(e, g, l)
 type(elliptic_t), intent(in) :: e
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 integer :: id, pid, off(3), nc(3), lof, loc
 real(dp) :: dxf(3), dxc(3)

 dxf = level_dx(g, l)
 dxc = level_dx(g, l - 1)
 nc = g%nb/2
 call fill_u(e, g, l)
 !$omp parallel do default(shared) private(id, pid, off, lof, loc) schedule(dynamic)
 do id = g%first(l), g%last(l)
    lof = lbound(g%blk(id)%u, 1)
    call k_residual(e%order, [g%nb, g%nb, g%nb], lof, dxf, g%blk(id)%u)
 enddo
 !$omp end parallel do
 call inject_level(g, l)
 call exchange_residual(g, l)
 do id = g%first(l-1), g%last(l-1)
    g%blk(id)%u(:,:,:,ifas) = g%blk(id)%u(:,:,:,ell_rhs)
 enddo
 call fill_u(e, g, l - 1)
 !$omp parallel do default(shared) private(id, pid, off, lof, loc) schedule(dynamic)
 do id = g%first(l), g%last(l)
    lof = lbound(g%blk(id)%u, 1)
    call parent_offset(g, id, pid, off)
    loc = lbound(g%blk(pid)%u, 1)
    call k_fas_rhs(e%order, nc, off, dxc, lof, g%blk(id)%u, loc, g%blk(pid)%u, .false.)
 enddo
 !$omp end parallel do
 do id = g%first(l-1), g%last(l-1)
    g%blk(id)%u(:,:,:,iold) = g%blk(id)%u(:,:,:,ell_u)
 enddo

end subroutine restrict_level

!-----------------------------------------------------------------------
!+
!  Add to level l the change of level l-1 since restrict_level
!+
!-----------------------------------------------------------------------
subroutine prolong_level(e, g, l)
 type(elliptic_t), intent(in) :: e
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: l
 integer :: id, pid, off(3)

 call fill_u(e, g, l - 1)
 do id = g%first(l-1), g%last(l-1)
    g%blk(id)%u(:,:,:,iold) = g%blk(id)%u(:,:,:,ell_u) - g%blk(id)%u(:,:,:,iold)
 enddo
 !$omp parallel do default(shared) private(id, pid, off) schedule(dynamic)
 do id = g%first(l), g%last(l)
    call parent_offset(g, id, pid, off)
    call k_prolong([g%nb, g%nb, g%nb], off, lbound(g%blk(pid)%u, 1), g%blk(pid)%u, &
                   lbound(g%blk(id)%u, 1), g%blk(id)%u)
 enddo
 !$omp end parallel do

end subroutine prolong_level

!-----------------------------------------------------------------------
!+
!  Restriction from the root mesh to the first mesh below it
!+
!-----------------------------------------------------------------------
subroutine restrict_root(e, g)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(inout) :: g

 associate(b => g%blk(0), sb => e%sub(1))
    call restrict_uniform(e, [b%nx, b%ny, b%nz], lbound(b%u, 1), g%dx0, g%origin, e%order, b%u, sb)
 end associate

end subroutine restrict_root

!-----------------------------------------------------------------------
!+
!  Restriction from mesh s below the root to mesh s+1
!+
!-----------------------------------------------------------------------
subroutine restrict_sub(e, s)
 type(elliptic_t), intent(inout) :: e
 integer, intent(in) :: s

 call restrict_uniform(e, e%sub(s)%n, 1-ngsub, e%sub(s)%dx, e%sub(s)%origin, 2, e%sub(s)%a, e%sub(s+1))

end subroutine restrict_sub

!-----------------------------------------------------------------------
!+
!  Restriction from a uniform mesh (n nodes from origin, arrays af
!  from index lof, differences of the given order) to the mesh sb of
!  twice the spacing
!+
!-----------------------------------------------------------------------
subroutine restrict_uniform(e, n, lof, dx, origin, order, af, sb)
 type(elliptic_t), intent(in) :: e
 integer, intent(in) :: n(3), lof, order
 real(dp), intent(in) :: dx(3), origin(3)
 real(dp), intent(inout) :: af(lof:, lof:, lof:, :)
 type(sub_level), intent(inout) :: sb

 call fill_boundary(e, n, lof, dx, origin, af, ell_u)
 call k_residual(order, n, lof, dx, af)
 call k_average(sb%n, lof, af, 1-ngsub, sb%a, ell_u)
 call fill_boundary(e, sb%n, 1-ngsub, sb%dx, sb%origin, sb%a, ell_u)
 call k_fas_rhs(2, sb%n, [0, 0, 0], sb%dx, lof, af, 1-ngsub, sb%a, .true.)
 sb%a(:,:,:,iold) = sb%a(:,:,:,ell_u)

end subroutine restrict_uniform

!-----------------------------------------------------------------------
!+
!  Add to the root mesh the change of the first mesh below it
!+
!-----------------------------------------------------------------------
subroutine prolong_root(e, g)
 type(elliptic_t), intent(inout) :: e
 type(amr_grid), intent(inout) :: g

 associate(b => g%blk(0))
    call prolong_uniform(e, e%sub(1), [b%nx, b%ny, b%nz], lbound(b%u, 1), b%u)
 end associate

end subroutine prolong_root

!-----------------------------------------------------------------------
!+
!  Add to mesh s below the root the change of mesh s+1
!+
!-----------------------------------------------------------------------
subroutine prolong_sub(e, s)
 type(elliptic_t), intent(inout) :: e
 integer, intent(in) :: s

 call prolong_uniform(e, e%sub(s+1), e%sub(s)%n, 1-ngsub, e%sub(s)%a)

end subroutine prolong_sub

!-----------------------------------------------------------------------
!+
!  Add to a uniform mesh (nf nodes, arrays af from index lof) the
!  change since its restriction of the mesh sc of twice the spacing
!+
!-----------------------------------------------------------------------
subroutine prolong_uniform(e, sc, nf, lof, af)
 type(elliptic_t), intent(in) :: e
 type(sub_level), intent(inout) :: sc
 integer, intent(in) :: nf(3), lof
 real(dp), intent(inout) :: af(lof:, lof:, lof:, :)

 call fill_boundary(e, sc%n, 1-ngsub, sc%dx, sc%origin, sc%a, ell_u)
 sc%a(:,:,:,iold) = sc%a(:,:,:,ell_u) - sc%a(:,:,:,iold)
 call k_prolong_cells(nf, 1-ngsub, sc%a, lof, af)

end subroutine prolong_uniform

!-----------------------------------------------------------------------
!+
!  Weights of the second difference of the given order:
!  f'' = [w(0) f(x) + sum_m w(m) (f(x + m h) + f(x - m h))]/h^2
!+
!-----------------------------------------------------------------------
pure subroutine stencil_weights(order, w, nw)
 integer, intent(in) :: order
 real(dp), intent(out) :: w(0:2)
 integer, intent(out) :: nw

 if (order >= 4) then
    w = [-2.5_dp, 4._dp/3._dp, -1._dp/12._dp]
    nw = 2
 else
    w = [-2._dp, 1._dp, 0._dp]
    nw = 1
 endif

end subroutine stencil_weights

!-----------------------------------------------------------------------
!+
!  Sum over the neighbours of node (i,j,k) in the Laplacian of u,
!  without the node itself
!+
!-----------------------------------------------------------------------
pure real(dp) function neighbour_sum(nw, w, h2, lo, a, i, j, k) result(s)
 integer, intent(in) :: nw, lo, i, j, k
 real(dp), intent(in) :: w(0:2), h2(3)
 real(dp), intent(in) :: a(lo:, lo:, lo:, :)
 integer :: m

 s = 0._dp
 do m = 1, nw
    s = s + w(m)*((a(i+m, j, k, ell_u) + a(i-m, j, k, ell_u))*h2(1) &
                + (a(i, j+m, k, ell_u) + a(i, j-m, k, ell_u))*h2(2) &
                + (a(i, j, k+m, ell_u) + a(i, j, k-m, ell_u))*h2(3))
 enddo

end function neighbour_sum

!-----------------------------------------------------------------------
!+
!  Residual f - Laplacian(u) + c u at the n interior nodes of a mesh
!  of spacing dx whose arrays start at index lo
!+
!-----------------------------------------------------------------------
pure subroutine k_residual(order, n, lo, dx, a)
 integer, intent(in) :: order, n(3), lo
 real(dp), intent(in) :: dx(3)
 real(dp), intent(inout) :: a(lo:, lo:, lo:, :)
 real(dp) :: w(0:2), h2(3), diag
 integer :: i, j, k, nw

 call stencil_weights(order, w, nw)
 h2 = 1._dp/dx**2
 diag = w(0)*sum(h2)
 do k = 1, n(3)
    do j = 1, n(2)
       do i = 1, n(1)
          a(i, j, k, iwork) = a(i, j, k, ifas) - neighbour_sum(nw, w, h2, lo, a, i, j, k) &
                            - (diag - a(i, j, k, ell_coef))*a(i, j, k, ell_u)
       enddo
    enddo
 enddo

end subroutine k_residual

!-----------------------------------------------------------------------
!+
!  Gauss-Seidel update of the nodes of one colour (parity of i+j+k)
!+
!-----------------------------------------------------------------------
pure subroutine k_sweep(order, n, lo, dx, a, colour)
 integer, intent(in) :: order, n(3), lo, colour
 real(dp), intent(in) :: dx(3)
 real(dp), intent(inout) :: a(lo:, lo:, lo:, :)
 real(dp) :: w(0:2), h2(3), diag
 integer :: i, j, k, nw

 call stencil_weights(order, w, nw)
 h2 = 1._dp/dx**2
 diag = w(0)*sum(h2)
 do k = 1, n(3)
    do j = 1, n(2)
       do i = 1 + modulo(j + k + 1 + colour, 2), n(1), 2
          a(i, j, k, ell_u) = (a(i, j, k, ifas) - neighbour_sum(nw, w, h2, lo, a, i, j, k)) &
                              /(diag - a(i, j, k, ell_coef))
       enddo
    enddo
 enddo

end subroutine k_sweep

!-----------------------------------------------------------------------
!+
!  Variable iv of the coarse mesh at local nodes off+i, i = 1-m..nc+m,
!  from the coincident fine nodes 2i-1
!+
!-----------------------------------------------------------------------
pure subroutine k_inject(nc, off, m, lof, af, loc, ac, iv)
 integer, intent(in) :: nc(3), off(3), m, lof, loc, iv
 real(dp), intent(in) :: af(lof:, lof:, lof:, :)
 real(dp), intent(inout) :: ac(loc:, loc:, loc:, :)
 integer :: i, j, k

 do k = 1 - m, nc(3) + m
    do j = 1 - m, nc(2) + m
       do i = 1 - m, nc(1) + m
          ac(off(1)+i, off(2)+j, off(3)+k, iv) = af(2*i-1, 2*j-1, 2*k-1, iv)
       enddo
    enddo
 enddo

end subroutine k_inject

!-----------------------------------------------------------------------
!+
!  Right-hand side of the coarse mesh (spacing dxc) at the nodes
!  off+i, i = 1..nc: the coarse operator on the coarse solution plus
!  the restricted fine residual. The coarse node either coincides
!  with fine node 2i-1 (full weighting of the 27 fine nodes about it)
!  or, with cells true, is the centre of the 8 fine nodes 2i-1, 2i
!  (their mean)
!+
!-----------------------------------------------------------------------
pure subroutine k_fas_rhs(order, nc, off, dxc, lof, af, loc, ac, cells)
 integer, intent(in) :: order, nc(3), off(3), lof, loc
 real(dp), intent(in) :: dxc(3)
 real(dp), intent(in) :: af(lof:, lof:, lof:, :)
 real(dp), intent(inout) :: ac(loc:, loc:, loc:, :)
 logical, intent(in) :: cells
 real(dp), parameter :: wf(-1:1) = [0.25_dp, 0.5_dp, 0.25_dp]
 real(dp) :: w(0:2), h2(3), diag, r
 integer :: i, j, k, ic, jc, kc, di, dj, dk, nw

 call stencil_weights(order, w, nw)
 h2 = 1._dp/dxc**2
 diag = w(0)*sum(h2)
 do k = 1, nc(3)
    do j = 1, nc(2)
       do i = 1, nc(1)
          if (cells) then
             r = 0.125_dp*sum(af(2*i-1:2*i, 2*j-1:2*j, 2*k-1:2*k, iwork))
          else
             r = 0._dp
             do dk = -1, 1
                do dj = -1, 1
                   do di = -1, 1
                      r = r + wf(di)*wf(dj)*wf(dk)*af(2*i-1+di, 2*j-1+dj, 2*k-1+dk, iwork)
                   enddo
                enddo
             enddo
          endif
          ic = off(1) + i
          jc = off(2) + j
          kc = off(3) + k
          ac(ic, jc, kc, ifas) = neighbour_sum(nw, w, h2, loc, ac, ic, jc, kc) &
                               + (diag - ac(ic, jc, kc, ell_coef))*ac(ic, jc, kc, ell_u) + r
       enddo
    enddo
 enddo

end subroutine k_fas_rhs

!-----------------------------------------------------------------------
!+
!  Variable iv at the nc nodes of a coarse mesh as the mean of the 8
!  fine nodes 2i-1, 2i about each
!+
!-----------------------------------------------------------------------
pure subroutine k_average(nc, lof, af, loc, ac, iv)
 integer, intent(in) :: nc(3), lof, loc, iv
 real(dp), intent(in) :: af(lof:, lof:, lof:, :)
 real(dp), intent(inout) :: ac(loc:, loc:, loc:, :)
 integer :: i, j, k

 do k = 1, nc(3)
    do j = 1, nc(2)
       do i = 1, nc(1)
          ac(i, j, k, iv) = 0.125_dp*sum(af(2*i-1:2*i, 2*j-1:2*j, 2*k-1:2*k, iv))
       enddo
    enddo
 enddo

end subroutine k_average

!-----------------------------------------------------------------------
!+
!  Add to u at the nf nodes of the fine mesh the change of the coarse
!  solution (held in iold) by trilinear interpolation, the coarse
!  node i being midway between fine nodes 2i-1 and 2i
!+
!-----------------------------------------------------------------------
pure subroutine k_prolong_cells(nf, loc, ac, lof, af)
 integer, intent(in) :: nf(3), loc, lof
 real(dp), intent(in) :: ac(loc:, loc:, loc:, :)
 real(dp), intent(inout) :: af(lof:, lof:, lof:, :)
 integer :: i, j, k, i0, j0, k0, i1, j1, k1

 ! nearest coarse node (weight 3/4 along each direction) and the next
 ! one on the side of the fine node (weight 1/4)
 do k = 1, nf(3)
    k0 = (k + 1)/2
    k1 = k0 + 1 - 2*modulo(k, 2)
    do j = 1, nf(2)
       j0 = (j + 1)/2
       j1 = j0 + 1 - 2*modulo(j, 2)
       do i = 1, nf(1)
          i0 = (i + 1)/2
          i1 = i0 + 1 - 2*modulo(i, 2)
          af(i, j, k, ell_u) = af(i, j, k, ell_u) + (1._dp/64._dp)* &
             (27._dp*ac(i0, j0, k0, iold) &
             + 9._dp*(ac(i1, j0, k0, iold) + ac(i0, j1, k0, iold) + ac(i0, j0, k1, iold)) &
             + 3._dp*(ac(i1, j1, k0, iold) + ac(i1, j0, k1, iold) + ac(i0, j1, k1, iold)) &
             + ac(i1, j1, k1, iold))
       enddo
    enddo
 enddo

end subroutine k_prolong_cells

!-----------------------------------------------------------------------
!+
!  Add to u at the nf interior nodes of the fine mesh the change of the
!  coarse solution (held in iold), by trilinear interpolation: fine
!  node 2i-1 coincides with coarse node off+i
!+
!-----------------------------------------------------------------------
pure subroutine k_prolong(nf, off, loc, ac, lof, af)
 integer, intent(in) :: nf(3), off(3), loc, lof
 real(dp), intent(in) :: ac(loc:, loc:, loc:, :)
 real(dp), intent(inout) :: af(lof:, lof:, lof:, :)
 integer :: i, j, k, i0, j0, k0, i1, j1, k1

 do k = 1, nf(3)
    k0 = off(3) + (k + 1)/2
    k1 = k0 + 1 - modulo(k, 2)
    do j = 1, nf(2)
       j0 = off(2) + (j + 1)/2
       j1 = j0 + 1 - modulo(j, 2)
       do i = 1, nf(1)
          i0 = off(1) + (i + 1)/2
          i1 = i0 + 1 - modulo(i, 2)
          af(i, j, k, ell_u) = af(i, j, k, ell_u) + 0.125_dp* &
             (ac(i0, j0, k0, iold) + ac(i1, j0, k0, iold) + ac(i0, j1, k0, iold) + ac(i1, j1, k0, iold) &
            + ac(i0, j0, k1, iold) + ac(i1, j0, k1, iold) + ac(i0, j1, k1, iold) + ac(i1, j1, k1, iold))
       enddo
    enddo
 enddo

end subroutine k_prolong

end module elliptic_amr
