!--------------------------------------------------------------------------!
! NR code — finite differences on a periodic uniform mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module mesh_fd
!
! Centred finite-difference gradient and Laplacian of order 2, 4 or 6 on
! a periodic cubic mesh, together with their Fourier symbols. The stencil
! weights are those of fd_operators. The symbols
! are what the spectral solvers and the transverse-traceless projector
! use, so that those operators are exact inverses/annihilators of the
! stencils applied in real space.
!
! The mesh may instead be isolated (mesh%periodic false). A stencil
! that reaches beyond the last node along its direction then takes there
! the value of that node times (r_b/r_g)^power, with r_b and r_g the
! distances of the node and of the point beyond it from mesh%centre: the
! field is taken to fall off as r^-power outside the mesh. The operators
! are then no longer antisymmetric or symmetric, so each can also be
! applied transposed.
!
! An isolated mesh may be a set of nested patches of equal size, each
! finer by a power of two (mesh_set_patches), with the fields of all
! patches stacked in one array. The same stencils are applied on every
! patch; the values beyond a finer patch are interpolated from the
! level below, and a node of a coarser patch covered by a finer one
! takes the value of the finer node. Both are fixed linear
! combinations of the nodes, stored once, so every operator still has
! an exact transpose.
!
! :References: Fornberg (1988), Math. Comp. 51, 699
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, fd_operators
!
 use kinds,        only: dp
 use fd_operators, only: fd_stencil_d1, fd_stencil_d2, fd_rmax
 implicit none

 ! cubic mesh: node i sits at xmin + (i-1)*dx, i = 1..n
 type mesh_t
    integer  :: n     = 0        ! points per dimension (a power of two)
    integer  :: order = 4        ! order of the finite differences
    real(dp) :: dx    = 1._dp    ! mesh spacing
    real(dp) :: xmin(3) = 0._dp  ! position of node (1,1,1)
    integer  :: nself = 16       ! size of the mesh on which particle self-fields are found (0: no subtraction)
    real(dp) :: kfilter = 1._dp  ! fraction of the Nyquist wavenumber kept by the transverse-traceless projector
    real(dp) :: sigma = 0._dp    ! width of Gaussian particles in units of dx (0: cubic B-spline particles)
    logical  :: periodic = .true.  ! false: fields fall off as a power of the distance from centre
    real(dp) :: centre(3) = 0._dp
    ! nested patches (mesh_set_patches); not allocated for a single mesh
    integer  :: npatch = 1
    integer,  allocatable :: level(:)      ! level of each patch
    integer,  allocatable :: lo(:,:)       ! global index on its level of the first node of each patch
    integer,  allocatable :: own(:)        ! node that carries the value at each node
    real(dp), allocatable :: vol(:,:,:)    ! cell volume of each node over dx^3, zero if covered
    ! points beyond each patch reached by the stencils: first point of
    ! each patch, local indices of each point, its first source, and
    ! the sources with their weights
    integer,  allocatable :: gfirst(:), gnode(:,:), gptr(:), gsrc(:)
    real(dp), allocatable :: gw(:)
 end type mesh_t

 integer, parameter :: maxhalf = 3   ! half-width of the widest stencil
 integer, parameter :: maxsrc = 216  ! most nodes a point beyond a patch is interpolated from

 public :: mesh_t, mesh_gradient, mesh_gradient_adjoint, mesh_laplacian, mesh_laplacian_tensor, mesh_second
 public :: deriv_symbol, laplacian_symbol, mesh_symbols
 public :: mesh_set_patches, mesh_restrict, mesh_restrict_transpose, mesh_nk, mesh_spacing, mesh_finest, mesh_node, mesh_weight

 private

contains

!-----------------------------------------------------------------------
!+
!  Coefficients c(m) of the first derivative,
!  f'(x) = sum_m c(m) [f(x+m dx) - f(x-m dx)] / dx
!+
!-----------------------------------------------------------------------
pure subroutine first_coeffs(order, c)
 integer,  intent(in)  :: order
 real(dp), intent(out) :: c(maxhalf)
 real(dp) :: w(-fd_rmax:fd_rmax), den

 call fd_stencil_d1(order, w, den)
 c = w(1:maxhalf)/den

end subroutine first_coeffs

!-----------------------------------------------------------------------
!+
!  Coefficients of the second derivative,
!  f''(x) = { c0 f(x) + sum_m c(m) [f(x+m dx) + f(x-m dx)] } / dx^2
!+
!-----------------------------------------------------------------------
pure subroutine second_coeffs(order, c0, c)
 integer,  intent(in)  :: order
 real(dp), intent(out) :: c0, c(maxhalf)
 real(dp) :: w(-fd_rmax:fd_rmax), den

 call fd_stencil_d2(order, w, den)
 c0 = w(0)/den
 c  = w(1:maxhalf)/den

end subroutine second_coeffs

!-----------------------------------------------------------------------
!+
!  Table of periodic neighbours: nbr(m,i) is the index of node i+m
!+
!-----------------------------------------------------------------------
pure subroutine neighbours(n, nbr)
 integer, intent(in)  :: n
 integer, intent(out) :: nbr(-maxhalf:maxhalf, n)
 integer :: i, m

 do i = 1, n
    do m = -maxhalf, maxhalf
       nbr(m, i) = modulo(i - 1 + m, n) + 1
    enddo
 enddo

end subroutine neighbours

!-----------------------------------------------------------------------
!+
!  Value of an optional fall-off power (1 if absent)
!+
!-----------------------------------------------------------------------
pure real(dp) function option(power)
 real(dp), intent(in), optional :: power

 option = 1._dp
 if (present(power)) option = power

end function option

!-----------------------------------------------------------------------
!+
!  Value of an optional flag (false if absent)
!+
!-----------------------------------------------------------------------
pure logical function flag(present_flag)
 logical, intent(in), optional :: present_flag

 flag = .false.
 if (present(present_flag)) flag = present_flag

end function flag

!-----------------------------------------------------------------------
!+
!  On an isolated mesh, add to out the stencil
!
!    c0 f(x) + sum_m c(m) [f(x + m dx e) + sgn f(x - m dx e)]
!
!  along direction idir (sgn = -1 for a first derivative, +1 for a
!  second), or its transpose applied to f. A point beyond the last
!  node of its line takes the value of that node times
!  (r_b/r_g)^power.
!+
!-----------------------------------------------------------------------
subroutine add_line_stencil(mesh, idir, c0, c, sgn, power, transpose, f, out)
 type(mesh_t), intent(in)    :: mesh
 integer,      intent(in)    :: idir
 real(dp),     intent(in)    :: c0, c(maxhalf), sgn, power
 logical,      intent(in)    :: transpose
 real(dp),     intent(in)    :: f(:,:,:)
 real(dp),     intent(inout) :: out(:,:,:)
 integer  :: n, ia, ib, ic, m, is, p1, p2, j(3), jn(3)
 real(dp) :: w, xb(3), xg(3), cm

 n = mesh%n
 ! the two directions across the line; the outer loop runs over one
 ! of them, so that no two threads write to the same line
 p1 = modulo(idir, 3) + 1
 p2 = modulo(idir + 1, 3) + 1
 !$omp parallel do default(shared) private(ia,ib,ic,m,is,j,jn,w,xb,xg,cm)
 do ia = 1, n
    do ib = 1, n
       do ic = 1, n
          j(p2) = ia
          j(p1) = ib
          j(idir) = ic
          out(j(1),j(2),j(3)) = out(j(1),j(2),j(3)) + c0*f(j(1),j(2),j(3))
          do m = 1, mesh%order/2
             do is = -1, 1, 2
                cm = c(m)*merge(1._dp, sgn, is > 0)
                jn = j
                jn(idir) = ic + is*m
                w = 1._dp
                if (jn(idir) < 1 .or. jn(idir) > n) then
                   xg = mesh%xmin + (jn - 1)*mesh%dx - mesh%centre
                   jn(idir) = max(1, min(n, jn(idir)))
                   xb = mesh%xmin + (jn - 1)*mesh%dx - mesh%centre
                   w = (norm2(xb)/norm2(xg))**power
                endif
                if (transpose) then
                   out(jn(1),jn(2),jn(3)) = out(jn(1),jn(2),jn(3)) + cm*w*f(j(1),j(2),j(3))
                else
                   out(j(1),j(2),j(3)) = out(j(1),j(2),j(3)) + cm*w*f(jn(1),jn(2),jn(3))
                endif
             enddo
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine add_line_stencil

!-----------------------------------------------------------------------
!+
!  On an isolated mesh, add to out the first-derivative stencils along
!  directions k and l (k /= l) applied one after the other to f,
!
!    sum_m sum_m' c(m) c(m') s s' f(x + s m dx e_k + s' m' dx e_l)
!
!  over both signs s, s', or the transpose applied to f. A point
!  beyond the mesh takes the value of the nearest node times
!  (r_b/r_g)^power.
!+
!-----------------------------------------------------------------------
subroutine add_cross_stencil(mesh, k, l, c, power, transpose, f, out)
 type(mesh_t), intent(in)    :: mesh
 integer,      intent(in)    :: k, l
 real(dp),     intent(in)    :: c(maxhalf), power
 logical,      intent(in)    :: transpose
 real(dp),     intent(in)    :: f(:,:,:)
 real(dp),     intent(inout) :: out(:,:,:)
 integer  :: n, ia, ib, ic, mk, ml, sk, sl, p, j(3), jn(3)
 real(dp) :: w, xb(3), xg(3), cm

 n = mesh%n
 ! the outer loop runs over the direction across both stencils, so
 ! that no two threads write to the same plane
 p = 6 - k - l
 !$omp parallel do default(shared) private(ia,ib,ic,mk,ml,sk,sl,j,jn,w,xb,xg,cm)
 do ia = 1, n
    do ib = 1, n
       do ic = 1, n
          j(p) = ia
          j(k) = ib
          j(l) = ic
          do mk = 1, mesh%order/2
             do ml = 1, mesh%order/2
                do sk = -1, 1, 2
                   do sl = -1, 1, 2
                      cm = c(mk)*c(ml)*sk*sl
                      jn = j
                      jn(k) = ib + sk*mk
                      jn(l) = ic + sl*ml
                      w = 1._dp
                      if (any(jn < 1 .or. jn > n)) then
                         xg = mesh%xmin + (jn - 1)*mesh%dx - mesh%centre
                         jn = max(1, min(n, jn))
                         xb = mesh%xmin + (jn - 1)*mesh%dx - mesh%centre
                         w = (norm2(xb)/norm2(xg))**power
                      endif
                      if (transpose) then
                         out(jn(1),jn(2),jn(3)) = out(jn(1),jn(2),jn(3)) + cm*w*f(j(1),j(2),j(3))
                      else
                         out(j(1),j(2),j(3)) = out(j(1),j(2),j(3)) + cm*w*f(jn(1),jn(2),jn(3))
                      endif
                   enddo
                enddo
             enddo
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine add_cross_stencil

!-----------------------------------------------------------------------
!+
!  Number of nodes along the third index of a field: the patches of a
!  nested mesh are stacked along it
!+
!-----------------------------------------------------------------------
pure integer function mesh_nk(mesh)
 type(mesh_t), intent(in) :: mesh

 mesh_nk = mesh%n*mesh%npatch

end function mesh_nk

!-----------------------------------------------------------------------
!+
!  Spacing of the patch that holds the nodes of third index k
!+
!-----------------------------------------------------------------------
pure real(dp) function mesh_spacing(mesh, k)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: k

 mesh_spacing = mesh%dx
 if (allocated(mesh%lo)) mesh_spacing = mesh%dx/2**mesh%level((k - 1)/mesh%n + 1)

end function mesh_spacing

!-----------------------------------------------------------------------
!+
!  Smallest spacing of the mesh
!+
!-----------------------------------------------------------------------
pure real(dp) function mesh_finest(mesh)
 type(mesh_t), intent(in) :: mesh

 mesh_finest = mesh%dx
 if (allocated(mesh%lo)) mesh_finest = mesh%dx/2**maxval(mesh%level)

end function mesh_finest

!-----------------------------------------------------------------------
!+
!  Position of node (i,j,k)
!+
!-----------------------------------------------------------------------
pure function mesh_node(mesh, i, j, k) result(x)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: i, j, k
 real(dp) :: x(3)
 integer  :: p

 if (allocated(mesh%lo)) then
    p = (k - 1)/mesh%n + 1
    x = mesh%xmin + (mesh%lo(:,p) + (/i - 1, j - 1, k - 1 - (p - 1)*mesh%n/))*mesh%dx/2**mesh%level(p)
 else
    x = mesh%xmin + (/i - 1, j - 1, k - 1/)*mesh%dx
 endif

end function mesh_node

!-----------------------------------------------------------------------
!+
!  Volume of the cell of node (i,j,k) in units of dx^3: zero if the
!  node is covered by a finer patch
!+
!-----------------------------------------------------------------------
pure real(dp) function mesh_weight(mesh, i, j, k)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: i, j, k

 mesh_weight = 1._dp
 if (allocated(mesh%vol)) mesh_weight = mesh%vol(i,j,k)

end function mesh_weight

!-----------------------------------------------------------------------
!+
!  Position in a stacked field, counted along its storage, of the node
!  of global index f(1:3) on level l, or zero if no patch holds it
!+
!-----------------------------------------------------------------------
pure integer function find_node(mesh, l, f)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: l, f(3)
 integer :: p, d(3)

 find_node = 0
 do p = 1, mesh%npatch
    if (mesh%level(p) /= l) cycle
    d = f - mesh%lo(:,p)
    if (any(d < 0 .or. d >= mesh%n)) cycle
    find_node = 1 + d(1) + mesh%n*(d(2) + mesh%n*(d(3) + (p - 1)*mesh%n))
    return
 enddo

end function find_node

!-----------------------------------------------------------------------
!+
!  As find_node, but for the node of the finest patch that coincides
!  with the given one: the node that carries the value there
!+
!-----------------------------------------------------------------------
pure integer function finest_node(mesh, l, f)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: l, f(3)
 integer :: ll, ff(3), next

 finest_node = find_node(mesh, l, f)
 if (finest_node == 0) return
 ll = l
 ff = f
 do
    next = find_node(mesh, ll + 1, 2*ff)
    if (next == 0) exit
    finest_node = next
    ll = ll + 1
    ff = 2*ff
 enddo

end function finest_node

!-----------------------------------------------------------------------
!+
!  The nodes src(1:ns) and weights w(1:ns) that give the value at the
!  point of local indices g(1:3) beyond the nodes of patch p. Beyond
!  the root it is the nearest node, and w is the ratio r_b/r_g of the
!  distances from the centre, to be raised to the power of the
!  fall-off. Beyond a finer patch it is the node of another patch of
!  the same level if there is one, otherwise the interpolation from the
!  next coarser level by 6-point Lagrange polynomials in each direction
!  in which the point lies between the coarse nodes.
!+
!-----------------------------------------------------------------------
subroutine ghost_sources(mesh, p, g, ns, src, w)
 type(mesh_t), intent(in)  :: mesh
 integer,      intent(in)  :: p, g(3)
 integer,      intent(out) :: ns, src(maxsrc)
 real(dp),     intent(out) :: w(maxsrc)
 real(dp), parameter :: lag(6) = (/3._dp, -25._dp, 150._dp, 150._dp, -25._dp, 3._dp/)/256._dp
 integer  :: l, f(3), d, nd(3), cd(6,3), i1, i2, i3, m, jb(3)
 real(dp) :: wd(6,3), xg(3), xb(3)

 l = mesh%level(p)
 f = mesh%lo(:,p) + g - 1
 if (l == 0) then
    jb = max(1, min(mesh%n, g))
    xg = mesh%xmin + (g - 1)*mesh%dx - mesh%centre
    xb = mesh%xmin + (jb - 1)*mesh%dx - mesh%centre
    ns = 1
    src(1) = finest_node(mesh, 0, jb - 1)
    w(1) = norm2(xb)/norm2(xg)
    return
 endif
 ns = 1
 src(1) = finest_node(mesh, l, f)
 w(1) = 1._dp
 if (src(1) > 0) return
 do d = 1, 3
    if (modulo(f(d), 2) == 0) then
       nd(d) = 1
       cd(1,d) = f(d)/2
       wd(1,d) = 1._dp
    else
       nd(d) = 6
       do m = 1, 6
          cd(m,d) = (f(d) - 1)/2 - 3 + m
       enddo
       wd(:,d) = lag
    endif
 enddo
 ns = 0
 do i3 = 1, nd(3)
    do i2 = 1, nd(2)
       do i1 = 1, nd(1)
          ns = ns + 1
          src(ns) = finest_node(mesh, l - 1, (/cd(i1,1), cd(i2,2), cd(i3,3)/))
          if (src(ns) == 0) error stop 'mesh_fd: a patch is too close to the edge of the level below it'
          w(ns) = wd(i1,1)*wd(i2,2)*wd(i3,3)
       enddo
    enddo
 enddo

end subroutine ghost_sources

!-----------------------------------------------------------------------
!+
!  Make the mesh a set of nested patches, each of mesh%n nodes per
!  dimension: patch p has spacing dx/2^level(p) and its first node has
!  global index lo(1:3,p) on its level, node F of level l being at
!  xmin + F dx/2^l, so that node 2F of the next level coincides with
!  it. The first patch must be the root, level 0 at lo = 0, and patches
!  of one level must not overlap. A field on such a mesh is stored as
!  f(n,n,n*npatch), the patches stacked along the third index. Where a
!  finer patch has a node at the position of a coarser one, the finer
!  node carries the value: the coarser one is covered, and is neither
!  read nor written by the operators. The mesh is isolated.
!+
!-----------------------------------------------------------------------
subroutine mesh_set_patches(mesh, level, lo)
 type(mesh_t), intent(inout) :: mesh
 integer,      intent(in)    :: level(:), lo(:,:)
 integer  :: np, n, p, i, j, k, lin, ig, ipass, ns, src(maxsrc), nnz, e1, e2
 real(dp) :: w(maxsrc)

 np = size(level)
 n  = mesh%n
 if (level(1) /= 0 .or. any(lo(:,1) /= 0) .or. count(level == 0) /= 1) &
    error stop 'mesh_set_patches: the first patch must be the only one of level 0'
 if (allocated(mesh%lo)) deallocate(mesh%level, mesh%lo, mesh%own, mesh%vol, mesh%gfirst, mesh%gnode, &
                                    mesh%gptr, mesh%gsrc, mesh%gw)
 mesh%npatch   = np
 mesh%periodic = .false.
 allocate(mesh%level(np), mesh%lo(3,np), mesh%own(n**3*np), mesh%vol(n,n,n*np))
 mesh%level = level
 mesh%lo    = lo(1:3,1:np)
 ! the node that carries the value at each node, and the cell volumes
 !$omp parallel do default(shared) private(p,i,j,k,lin)
 do p = 1, np
    do k = 1, n
       do j = 1, n
          do i = 1, n
             lin = i + n*(j - 1 + n*(k - 1 + (p - 1)*n))
             mesh%own(lin) = finest_node(mesh, level(p), mesh%lo(:,p) + (/i, j, k/) - 1)
             mesh%vol(i,j,k+(p-1)*n) = merge(0.125_dp**level(p), 0._dp, mesh%own(lin) == lin)
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 ! the points beyond each patch that the stencils reach, with their
 ! sources: counted on the first pass, stored on the second
 e1 = 1 - maxhalf
 e2 = n + maxhalf
 ig = ((e2 - e1 + 1)**3 - n**3)*np
 allocate(mesh%gfirst(np+1), mesh%gnode(3,ig), mesh%gptr(ig+1))
 do ipass = 1, 2
    ig  = 0
    nnz = 0
    do p = 1, np
       mesh%gfirst(p) = ig + 1
       do k = e1, e2
          do j = e1, e2
             do i = e1, e2
                if (all((/i, j, k/) >= 1 .and. (/i, j, k/) <= n)) cycle
                ig = ig + 1
                call ghost_sources(mesh, p, (/i, j, k/), ns, src, w)
                if (ipass == 2) then
                   mesh%gnode(:,ig) = (/i, j, k/)
                   mesh%gptr(ig) = nnz + 1
                   mesh%gsrc(nnz+1:nnz+ns) = src(1:ns)
                   mesh%gw(nnz+1:nnz+ns) = w(1:ns)
                endif
                nnz = nnz + ns
             enddo
          enddo
       enddo
    enddo
    mesh%gfirst(np+1) = ig + 1
    if (ipass == 1) allocate(mesh%gsrc(nnz), mesh%gw(nnz))
 enddo
 mesh%gptr(ig+1) = nnz + 1

end subroutine mesh_set_patches

!-----------------------------------------------------------------------
!+
!  Give every covered node of the stacked field f the value of the
!  node that covers it
!+
!-----------------------------------------------------------------------
subroutine mesh_restrict(mesh, f)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(inout) :: f(*)
 integer :: lin

 if (.not.allocated(mesh%lo)) return
 !$omp parallel do default(shared) private(lin)
 do lin = 1, size(mesh%own)
    if (mesh%own(lin) /= lin) f(lin) = f(mesh%own(lin))
 enddo
 !$omp end parallel do

end subroutine mesh_restrict

!-----------------------------------------------------------------------
!+
!  Transpose of mesh_restrict: add the value at every covered node of
!  the stacked field f to the node that covers it, and set it to zero
!+
!-----------------------------------------------------------------------
subroutine mesh_restrict_transpose(mesh, f)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(inout) :: f(*)
 integer :: lin

 if (.not.allocated(mesh%lo)) return
 ! several covered nodes may share the node that covers them
 do lin = 1, size(mesh%own)
    if (mesh%own(lin) /= lin) then
       f(mesh%own(lin)) = f(mesh%own(lin)) + f(lin)
       f(lin) = 0._dp
    endif
 enddo

end subroutine mesh_restrict_transpose

!-----------------------------------------------------------------------
!+
!  The values ext of the stacked field f on the nodes of patch p and on
!  the points beyond it that the stencils reach
!+
!-----------------------------------------------------------------------
subroutine patch_extend(mesh, p, power, f, ext)
 type(mesh_t), intent(in)  :: mesh
 integer,      intent(in)  :: p
 real(dp),     intent(in)  :: power, f(*)
 real(dp),     intent(out) :: ext(1-maxhalf:,1-maxhalf:,1-maxhalf:)
 integer  :: n, i, j, k, base, ig, s
 real(dp) :: val
 logical  :: root

 n    = mesh%n
 base = (p - 1)*n**3
 root = mesh%level(p) == 0
 !$omp parallel default(shared) private(i,j,k,ig,s,val)
 !$omp do
 do k = 1, n
    do j = 1, n
       do i = 1, n
          ext(i,j,k) = f(mesh%own(base + i + n*(j - 1 + n*(k - 1))))
       enddo
    enddo
 enddo
 !$omp end do
 !$omp do
 do ig = mesh%gfirst(p), mesh%gfirst(p+1) - 1
    val = 0._dp
    do s = mesh%gptr(ig), mesh%gptr(ig+1) - 1
       if (root) then
          val = val + mesh%gw(s)**power*f(mesh%gsrc(s))
       else
          val = val + mesh%gw(s)*f(mesh%gsrc(s))
       endif
    enddo
    ext(mesh%gnode(1,ig),mesh%gnode(2,ig),mesh%gnode(3,ig)) = val
 enddo
 !$omp end do
 !$omp end parallel

end subroutine patch_extend

!-----------------------------------------------------------------------
!+
!  Transpose of patch_extend: add to the stacked field out what each
!  node contributed to ext
!+
!-----------------------------------------------------------------------
subroutine patch_gather(mesh, p, power, ext, out)
 type(mesh_t), intent(in)    :: mesh
 integer,      intent(in)    :: p
 real(dp),     intent(in)    :: power, ext(1-maxhalf:,1-maxhalf:,1-maxhalf:)
 real(dp),     intent(inout) :: out(*)
 integer  :: n, i, j, k, base, ig, s, lin
 real(dp) :: val
 logical  :: root

 n    = mesh%n
 base = (p - 1)*n**3
 root = mesh%level(p) == 0
 do k = 1, n
    do j = 1, n
       do i = 1, n
          lin = mesh%own(base + i + n*(j - 1 + n*(k - 1)))
          out(lin) = out(lin) + ext(i,j,k)
       enddo
    enddo
 enddo
 do ig = mesh%gfirst(p), mesh%gfirst(p+1) - 1
    val = ext(mesh%gnode(1,ig),mesh%gnode(2,ig),mesh%gnode(3,ig))
    if (val == 0._dp) cycle
    do s = mesh%gptr(ig), mesh%gptr(ig+1) - 1
       if (root) then
          out(mesh%gsrc(s)) = out(mesh%gsrc(s)) + mesh%gw(s)**power*val
       else
          out(mesh%gsrc(s)) = out(mesh%gsrc(s)) + mesh%gw(s)*val
       endif
    enddo
 enddo

end subroutine patch_gather

!-----------------------------------------------------------------------
!+
!  The stencil c0 f(x) + sum_m c(m) [f(x + m e) + sgn f(x - m e)] along
!  direction idir on one patch: added to b from the extended values
!  ext, or (transpose) its transpose applied to a added to ext
!+
!-----------------------------------------------------------------------
subroutine line_kernel(n, half, idir, c0, c, sgn, transpose, ext, a, b)
 integer,  intent(in)    :: n, half, idir
 real(dp), intent(in)    :: c0, c(maxhalf), sgn
 logical,  intent(in)    :: transpose
 real(dp), intent(inout) :: ext(1-maxhalf:,1-maxhalf:,1-maxhalf:)
 real(dp), intent(in)    :: a(:,:,:)
 real(dp), intent(inout) :: b(:,:,:)
 integer  :: i, j, k, m, e(3), q(3), qp(3), qm(3), lo(3), hi(3)
 real(dp) :: s

 e = 0
 e(idir) = 1
 lo = 1 - half*e
 hi = n + half*e
 if (.not.transpose) then
    !$omp parallel do default(shared) private(i,j,k,m,s)
    do k = 1, n
       do j = 1, n
          do i = 1, n
             s = c0*ext(i,j,k)
             do m = 1, half
                s = s + c(m)*(ext(i+m*e(1),j+m*e(2),k+m*e(3)) + sgn*ext(i-m*e(1),j-m*e(2),k-m*e(3)))
             enddo
             b(i,j,k) = b(i,j,k) + s
          enddo
       enddo
    enddo
    !$omp end parallel do
 else
    ! each extended point collects from the nodes whose stencil reaches it
    !$omp parallel do default(shared) private(i,j,k,m,s,q,qp,qm)
    do k = lo(3), hi(3)
       do j = lo(2), hi(2)
          do i = lo(1), hi(1)
             q = (/i, j, k/)
             s = 0._dp
             if (q(idir) >= 1 .and. q(idir) <= n) s = c0*a(i,j,k)
             do m = 1, half
                qm = q - m*e
                qp = q + m*e
                if (qm(idir) >= 1 .and. qm(idir) <= n) s = s + c(m)*a(qm(1),qm(2),qm(3))
                if (qp(idir) >= 1 .and. qp(idir) <= n) s = s + sgn*c(m)*a(qp(1),qp(2),qp(3))
             enddo
             ext(i,j,k) = ext(i,j,k) + s
          enddo
       enddo
    enddo
    !$omp end parallel do
 endif

end subroutine line_kernel

!-----------------------------------------------------------------------
!+
!  The first-derivative stencils along directions k and l (k /= l)
!  applied one after the other on one patch, with the arguments of
!  line_kernel
!+
!-----------------------------------------------------------------------
subroutine cross_kernel(n, half, k, l, c, transpose, ext, a, b)
 integer,  intent(in)    :: n, half, k, l
 real(dp), intent(in)    :: c(maxhalf)
 logical,  intent(in)    :: transpose
 real(dp), intent(inout) :: ext(1-maxhalf:,1-maxhalf:,1-maxhalf:)
 real(dp), intent(in)    :: a(:,:,:)
 real(dp), intent(inout) :: b(:,:,:)
 integer  :: i1, i2, i3, mk, ml, sk, sl, ek(3), el(3), q(3), lo(3), hi(3)
 real(dp) :: s

 ek = 0
 ek(k) = 1
 el = 0
 el(l) = 1
 lo = 1
 hi = n
 if (transpose) then
    lo = 1 - half*(ek + el)
    hi = n + half*(ek + el)
 endif
 !$omp parallel do default(shared) private(i1,i2,i3,mk,ml,sk,sl,q,s)
 do i3 = lo(3), hi(3)
    do i2 = lo(2), hi(2)
       do i1 = lo(1), hi(1)
          s = 0._dp
          do mk = 1, half
             do ml = 1, half
                do sk = -1, 1, 2
                   do sl = -1, 1, 2
                      if (transpose) then
                         q = (/i1, i2, i3/) - sk*mk*ek - sl*ml*el
                         if (any(q < 1 .or. q > n)) cycle
                         s = s + c(mk)*c(ml)*sk*sl*a(q(1),q(2),q(3))
                      else
                         q = (/i1, i2, i3/) + sk*mk*ek + sl*ml*el
                         s = s + c(mk)*c(ml)*sk*sl*ext(q(1),q(2),q(3))
                      endif
                   enddo
                enddo
             enddo
          enddo
          if (transpose) then
             ext(i1,i2,i3) = ext(i1,i2,i3) + s
          else
             b(i1,i2,i3) = b(i1,i2,i3) + s
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine cross_kernel

!-----------------------------------------------------------------------
!+
!  A derivative of the stacked field f on nested patches, or its
!  transpose applied to f: the first derivative along k (l = 0), the
!  second derivative along k and l, or the Laplacian (k = 0). The
!  result at a covered node is the derivative of the values that cover
!  it and its neighbours; the transpose adds nothing to covered nodes.
!+
!-----------------------------------------------------------------------
subroutine patch_operator(mesh, k, l, power, transpose, f, out)
 type(mesh_t), intent(in)  :: mesh
 integer,      intent(in)  :: k, l
 real(dp),     intent(in)  :: power
 logical,      intent(in)  :: transpose
 real(dp),     intent(in)  :: f(:,:,:)
 real(dp),     intent(out) :: out(:,:,:)
 real(dp), allocatable :: ext(:,:,:)
 real(dp) :: c1(maxhalf), c0, c2(maxhalf), h
 integer  :: n, p, k0, half, m, e1, e2

 n    = mesh%n
 half = mesh%order/2
 e1   = 1 - maxhalf
 e2   = n + maxhalf
 allocate(ext(e1:e2,e1:e2,e1:e2))
 call first_coeffs(mesh%order, c1)
 call second_coeffs(mesh%order, c0, c2)
 out = 0._dp
 do p = 1, mesh%npatch
    h  = mesh%dx/2**mesh%level(p)
    k0 = (p - 1)*n
    if (transpose) then
       ext = 0._dp
    else
       call patch_extend(mesh, p, power, f, ext)
    endif
    if (k == 0) then
       do m = 1, 3
          call line_kernel(n, half, m, c0/h**2, c2/h**2, 1._dp, transpose, ext, f(:,:,k0+1:k0+n), out(:,:,k0+1:k0+n))
       enddo
    elseif (l == 0) then
       call line_kernel(n, half, k, 0._dp, c1/h, -1._dp, transpose, ext, f(:,:,k0+1:k0+n), out(:,:,k0+1:k0+n))
    elseif (k == l) then
       call line_kernel(n, half, k, c0/h**2, c2/h**2, 1._dp, transpose, ext, f(:,:,k0+1:k0+n), out(:,:,k0+1:k0+n))
    else
       call cross_kernel(n, half, k, l, c1/h, transpose, ext, f(:,:,k0+1:k0+n), out(:,:,k0+1:k0+n))
    endif
    if (transpose) call patch_gather(mesh, p, power, ext, out)
 enddo
 deallocate(ext)

end subroutine patch_operator

!-----------------------------------------------------------------------
!+
!  Centred derivative of f along direction idir. On an isolated mesh f
!  falls off as r^-power beyond it (1 by default), and the operator
!  can be applied transposed
!+
!-----------------------------------------------------------------------
subroutine mesh_gradient(mesh, f, idir, df, power, transpose)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:)
 integer,      intent(in)  :: idir
 real(dp),     intent(out) :: df(:,:,:)
 real(dp),     intent(in), optional :: power
 logical,      intent(in), optional :: transpose
 integer  :: nbr(-maxhalf:maxhalf, mesh%n)
 real(dp) :: c(maxhalf)
 integer  :: i, j, k, m, n

 n = mesh%n
 if (allocated(mesh%lo)) then
    call patch_operator(mesh, idir, 0, option(power), flag(transpose), f, df)
    return
 endif
 call first_coeffs(mesh%order, c)
 c = c/mesh%dx
 if (.not.mesh%periodic) then
    df = 0._dp
    call add_line_stencil(mesh, idir, 0._dp, c, -1._dp, option(power), flag(transpose), f, df)
    return
 endif
 call neighbours(n, nbr)
 df = 0._dp
 !$omp parallel do default(shared) private(i,j,k,m)
 do k = 1, n
    do j = 1, n
       do m = 1, mesh%order/2
          select case(idir)
          case(1)
             do i = 1, n
                df(i,j,k) = df(i,j,k) + c(m)*(f(nbr(m,i),j,k) - f(nbr(-m,i),j,k))
             enddo
          case(2)
             do i = 1, n
                df(i,j,k) = df(i,j,k) + c(m)*(f(i,nbr(m,j),k) - f(i,nbr(-m,j),k))
             enddo
          case default
             do i = 1, n
                df(i,j,k) = df(i,j,k) + c(m)*(f(i,j,nbr(m,k)) - f(i,j,nbr(-m,k)))
             enddo
          end select
       enddo
    enddo
 enddo
 !$omp end parallel do
 if (flag(transpose)) df = -df

end subroutine mesh_gradient

!-----------------------------------------------------------------------
!+
!  Minus the transpose of the gradient along idir applied to f: what
!  summation by parts puts in place of the gradient of f. On a periodic
!  mesh it is the gradient itself.
!+
!-----------------------------------------------------------------------
subroutine mesh_gradient_adjoint(mesh, f, idir, df, power)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:)
 integer,      intent(in)  :: idir
 real(dp),     intent(out) :: df(:,:,:)
 real(dp),     intent(in), optional :: power

 if (mesh%periodic) then
    call mesh_gradient(mesh, f, idir, df)
 else
    call mesh_gradient(mesh, f, idir, df, power, .true.)
    df = -df
 endif

end subroutine mesh_gradient_adjoint

!-----------------------------------------------------------------------
!+
!  Laplacian of f, with the same options as mesh_gradient
!+
!-----------------------------------------------------------------------
subroutine mesh_laplacian(mesh, f, lap, power, transpose)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:)
 real(dp),     intent(out) :: lap(:,:,:)
 real(dp),     intent(in), optional :: power
 logical,      intent(in), optional :: transpose
 integer  :: nbr(-maxhalf:maxhalf, mesh%n)
 real(dp) :: c0, c(maxhalf)
 integer  :: i, j, k, m, n

 n = mesh%n
 if (allocated(mesh%lo)) then
    call patch_operator(mesh, 0, 0, option(power), flag(transpose), f, lap)
    return
 endif
 call second_coeffs(mesh%order, c0, c)
 if (.not.mesh%periodic) then
    lap = 0._dp
    do m = 1, 3
       call add_line_stencil(mesh, m, c0/mesh%dx**2, c/mesh%dx**2, 1._dp, option(power), flag(transpose), f, lap)
    enddo
    return
 endif
 c0 = 3._dp*c0/mesh%dx**2
 c  = c/mesh%dx**2
 call neighbours(n, nbr)
 !$omp parallel do default(shared) private(i,j,k,m)
 do k = 1, n
    do j = 1, n
       do i = 1, n
          lap(i,j,k) = c0*f(i,j,k)
       enddo
       do m = 1, mesh%order/2
          do i = 1, n
             lap(i,j,k) = lap(i,j,k) + c(m)*(f(nbr(m,i),j,k) + f(nbr(-m,i),j,k) &
                                           + f(i,nbr(m,j),k) + f(i,nbr(-m,j),k) &
                                           + f(i,j,nbr(m,k)) + f(i,j,nbr(-m,k)))
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine mesh_laplacian

!-----------------------------------------------------------------------
!+
!  Second derivative of f along directions k and l: the compact stencil
!  if k = l, otherwise the gradient applied twice. On a periodic mesh
!  the operator is symmetric in both cases. On an isolated mesh the
!  fall-off is applied to f itself, also for k /= l.
!+
!-----------------------------------------------------------------------
subroutine mesh_second(mesh, f, k, l, d2f, power, transpose)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:)
 integer,      intent(in)  :: k, l
 real(dp),     intent(out) :: d2f(:,:,:)
 real(dp),     intent(in), optional :: power
 logical,      intent(in), optional :: transpose
 real(dp), allocatable :: df(:,:,:)
 real(dp) :: c0, c(maxhalf)
 integer  :: m, n

 n = mesh%n
 if (allocated(mesh%lo)) then
    call patch_operator(mesh, k, l, option(power), flag(transpose), f, d2f)
 elseif (k /= l) then
    if (mesh%periodic) then
       allocate(df(n,n,n))
       call mesh_gradient(mesh, f, k, df)
       call mesh_gradient(mesh, df, l, d2f)
       deallocate(df)
    else
       call first_coeffs(mesh%order, c)
       d2f = 0._dp
       call add_cross_stencil(mesh, k, l, c/mesh%dx, option(power), flag(transpose), f, d2f)
    endif
 elseif (.not.mesh%periodic) then
    call second_coeffs(mesh%order, c0, c)
    d2f = 0._dp
    call add_line_stencil(mesh, k, c0/mesh%dx**2, c/mesh%dx**2, 1._dp, option(power), flag(transpose), f, d2f)
 else
    call second_coeffs(mesh%order, c0, c)
    d2f = c0*f
    do m = 1, mesh%order/2
       d2f = d2f + c(m)*(cshift(f, m, k) + cshift(f, -m, k))
    enddo
    d2f = d2f/mesh%dx**2
 endif

end subroutine mesh_second

!-----------------------------------------------------------------------
!+
!  Laplacian of each component of a field stored as f(:,:,:,ncomp)
!+
!-----------------------------------------------------------------------
subroutine mesh_laplacian_tensor(mesh, f, lap, power, transpose)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:,:)
 real(dp),     intent(out) :: lap(:,:,:,:)
 real(dp),     intent(in), optional :: power
 logical,      intent(in), optional :: transpose
 integer :: ic

 do ic = 1, size(f, 4)
    call mesh_laplacian(mesh, f(:,:,:,ic), lap(:,:,:,ic), power, transpose)
 enddo

end subroutine mesh_laplacian_tensor

!-----------------------------------------------------------------------
!+
!  Symbol of the first derivative: the stencil applied to exp(i k x)
!  gives i d exp(i k x) with d = deriv_symbol(order, k dx)/dx
!+
!-----------------------------------------------------------------------
pure function deriv_symbol(order, theta) result(d)
 integer,  intent(in) :: order
 real(dp), intent(in) :: theta
 real(dp) :: d, c(maxhalf)
 integer  :: m

 call first_coeffs(order, c)
 d = 0._dp
 do m = 1, order/2
    d = d + 2._dp*c(m)*sin(m*theta)
 enddo

end function deriv_symbol

!-----------------------------------------------------------------------
!+
!  Symbol of the one-dimensional second derivative (times dx^2); it is
!  negative or zero and tends to -theta^2 for small theta
!+
!-----------------------------------------------------------------------
pure function laplacian_symbol(order, theta) result(s)
 integer,  intent(in) :: order
 real(dp), intent(in) :: theta
 real(dp) :: s, c0, c(maxhalf)
 integer  :: m

 call second_coeffs(order, c0, c)
 s = c0
 do m = 1, order/2
    s = s + 2._dp*c(m)*cos(m*theta)
 enddo

end function laplacian_symbol

!-----------------------------------------------------------------------
!+
!  Symbols along one dimension for every Fourier index of the mesh:
!  dsym(i) for the gradient and lsym(i) for the second derivative, in
!  physical units
!+
!-----------------------------------------------------------------------
pure subroutine mesh_symbols(mesh, dsym, lsym)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(out) :: dsym(mesh%n), lsym(mesh%n)
 real(dp), parameter :: twopi = 6.283185307179586476925286766559_dp
 real(dp) :: theta
 integer  :: i

 do i = 1, mesh%n
    theta   = twopi*(i - 1)/mesh%n
    dsym(i) = deriv_symbol(mesh%order, theta)/mesh%dx
    lsym(i) = laplacian_symbol(mesh%order, theta)/mesh%dx**2
 enddo

end subroutine mesh_symbols

end module mesh_fd
