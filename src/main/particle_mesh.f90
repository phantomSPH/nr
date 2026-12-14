!--------------------------------------------------------------------------!
! NR code — transfer between particles and a periodic mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module particle_mesh
!
! Deposition of particle quantities onto the mesh and interpolation of
! mesh fields (and their gradients) to particle positions. The particle
! shape is the tensor-product cubic B-spline or, if mesh%sigma > 0, a
! Gaussian of that width. The same weights are used in both directions
! so that forces obtained by interpolation are exact derivatives of
! energies obtained by deposition. The B-spline weights sum to one for
! any particle position; the Gaussian weights do so to
! exp(-2 pi^2 sigma^2), in return for mesh sums that are smooth functions
! of the particle position to the same accuracy.
!
! On a mesh of nested patches (mesh_fd) the particle is a Gaussian of
! a given width in units of length, and the two directions are no
! longer the same operation. A density is the Gaussian at every node
! that is not covered, as the equations collocated there need it. A
! field is averaged over the particle by the sum on the nodes of one
! patch, the finest that holds the whole particle with no more than
! maxpts nodes across it, covered nodes taking the values of the nodes
! that cover them: a sum over one uniform lattice keeps its accuracy,
! which a sum across patches would lose. Each has its transpose (dual).
!
! :References: Hockney & Eastwood (1988), Computer Simulation Using Particles
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd
!
 use kinds,   only: dp
 use mesh_fd, only: mesh_t
 implicit none

 integer, parameter :: maxpts = 20   ! most nodes per dimension in the sum over a particle
 integer, parameter :: maxuni = 16   ! the same on a single mesh

 public :: deposit, interpolate

 private

contains

!-----------------------------------------------------------------------
!+
!  Cubic B-spline weights w(1:4) and their derivatives with respect to
!  position for the four nodes around a particle at offset u (0 <= u < 1,
!  in units of dx) from the second of them
!+
!-----------------------------------------------------------------------
pure subroutine bspline(u, dx, w, dw)
 real(dp), intent(in)  :: u, dx
 real(dp), intent(out) :: w(4), dw(4)

 w(1)  = (1._dp - u)**3/6._dp
 w(2)  = (3._dp*u**3 - 6._dp*u**2 + 4._dp)/6._dp
 w(3)  = (-3._dp*u**3 + 3._dp*u**2 + 3._dp*u + 1._dp)/6._dp
 w(4)  = u**3/6._dp
 dw(1) = -0.5_dp*(1._dp - u)**2
 dw(2) = 1.5_dp*u**2 - 2._dp*u
 dw(3) = -1.5_dp*u**2 + u + 0.5_dp
 dw(4) = 0.5_dp*u**2
 dw    = dw/dx

end subroutine bspline

!-----------------------------------------------------------------------
!+
!  Gaussian weights of standard deviation sigma (in units of dx) and
!  their derivatives with respect to position, for np nodes of which
!  the first lies at offset -(u + np/2 - 1) from the particle. The
!  weights are the continuum Gaussian sampled at the nodes: a smooth
!  shape wider than the mesh spacing is represented with spectral
!  accuracy, so sums over the mesh are independent of where the particle
!  sits within a cell to exp(-2 pi^2 sigma^2).
!+
!-----------------------------------------------------------------------
pure subroutine gaussian(u, dx, sigma, np, w, dw)
 real(dp), intent(in)  :: u, dx, sigma
 integer,  intent(in)  :: np
 real(dp), intent(out) :: w(np), dw(np)
 real(dp), parameter :: sqrt2pi = 2.5066282746310005024157652848110_dp
 real(dp) :: s
 integer  :: j

 do j = 1, np
    s     = j - np/2 - u            ! node position minus particle position
    w(j)  = exp(-0.5_dp*(s/sigma)**2)/(sqrt2pi*sigma)
    dw(j) = s/sigma**2*w(j)/dx
 enddo

end subroutine gaussian

!-----------------------------------------------------------------------
!+
!  Number of nodes per dimension that a particle touches: four for the
!  cubic B-spline, out to five standard deviations for a Gaussian
!+
!-----------------------------------------------------------------------
pure integer function npoints(mesh)
 type(mesh_t), intent(in) :: mesh

 npoints = 4
 if (mesh%sigma > 0._dp) npoints = min(2*ceiling(5._dp*mesh%sigma), maxuni, mesh%n)

end function npoints

!-----------------------------------------------------------------------
!+
!  Mesh indices idx(1:np,idim) and weights for a particle at position x
!+
!-----------------------------------------------------------------------
pure subroutine stencil(mesh, x, np, idx, w, dw)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: x(3)
 integer,      intent(out) :: np, idx(maxpts,3)
 real(dp),     intent(out) :: w(maxpts,3), dw(maxpts,3)
 real(dp) :: s
 integer  :: idim, i0, j

 np = npoints(mesh)
 do idim = 1, 3
    s  = (x(idim) - mesh%xmin(idim))/mesh%dx
    i0 = floor(s)
    if (mesh%sigma > 0._dp) then
       call gaussian(s - i0, mesh%dx, mesh%sigma, np, w(1:np,idim), dw(1:np,idim))
    else
       call bspline(s - i0, mesh%dx, w(1:4,idim), dw(1:4,idim))
    endif
    do j = 1, np
       idx(j,idim) = modulo(i0 + j - np/2, mesh%n) + 1
    enddo
 enddo

end subroutine stencil

!-----------------------------------------------------------------------
!+
!  Add the densities of nq quantities q carried by a particle at x to
!  the mesh fields f(:,:,:,1:nq); the volume integral of each added
!  density is q. On nested patches the particle has width sigma (a
!  length) and the density is added at the nodes that are not covered;
!  with dual, what is added is instead the transpose of the average
!  taken by interpolate, per unit volume of a cell of the root.
!+
!-----------------------------------------------------------------------
subroutine deposit(mesh, x, nq, q, f, sigma, dual)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: x(3)
 integer,      intent(in)    :: nq
 real(dp),     intent(in)    :: q(nq)
 real(dp),     intent(inout) :: f(:,:,:,:)
 real(dp),     intent(in), optional :: sigma
 logical,      intent(in), optional :: dual
 integer  :: idx(maxpts,3), np, i, j, k
 real(dp) :: w(maxpts,3), dw(maxpts,3), wt, fx(nq), dfx(3,nq), none(0,0,0,0)

 if (allocated(mesh%lo)) then
    if (.not.present(sigma)) error stop 'deposit: nested patches need the width of the particle'
    fx = q
    if (present(dual)) then
       if (dual) then
          call average_patch(mesh, x, sigma, nq, .true., none, f, fx, dfx)
          return
       endif
    endif
    call density_patches(mesh, x, sigma, nq, .false., none, f, fx, dfx)
    return
 endif
 call stencil(mesh, x, np, idx, w, dw)
 do k = 1, np
    do j = 1, np
       do i = 1, np
          wt = w(i,1)*w(j,2)*w(k,3)/mesh%dx**3
          f(idx(i,1),idx(j,2),idx(k,3),1:nq) = f(idx(i,1),idx(j,2),idx(k,3),1:nq) + wt*q
       enddo
    enddo
 enddo

end subroutine deposit

!-----------------------------------------------------------------------
!+
!  Kernel-weighted values fx(1:nq) and gradients dfx(1:3,1:nq) of the
!  mesh fields f(:,:,:,1:nq) at position x. On nested patches the
!  particle has width sigma (a length); with dual, the result is
!  instead the transpose of the density added by deposit, times the
!  volume of a cell of the root.
!+
!-----------------------------------------------------------------------
subroutine interpolate(mesh, x, nq, f, fx, dfx, sigma, dual)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: x(3)
 integer,      intent(in)  :: nq
 real(dp),     intent(in)  :: f(:,:,:,:)
 real(dp),     intent(out) :: fx(nq), dfx(3,nq)
 real(dp),     intent(in), optional :: sigma
 logical,      intent(in), optional :: dual
 integer  :: idx(maxpts,3), np, i, j, k, iq
 real(dp) :: w(maxpts,3), dw(maxpts,3), fc, none(0,0,0,0)

 if (allocated(mesh%lo)) then
    if (.not.present(sigma)) error stop 'interpolate: nested patches need the width of the particle'
    if (present(dual)) then
       if (dual) then
          call density_patches(mesh, x, sigma, nq, .true., f, none, fx, dfx)
          return
       endif
    endif
    call average_patch(mesh, x, sigma, nq, .false., f, none, fx, dfx)
    return
 endif
 call stencil(mesh, x, np, idx, w, dw)
 fx  = 0._dp
 dfx = 0._dp
 do iq = 1, nq
    do k = 1, np
       do j = 1, np
          do i = 1, np
             fc = f(idx(i,1),idx(j,2),idx(k,3),iq)
             fx(iq)    = fx(iq)    +  w(i,1)* w(j,2)* w(k,3)*fc
             dfx(1,iq) = dfx(1,iq) + dw(i,1)* w(j,2)* w(k,3)*fc
             dfx(2,iq) = dfx(2,iq) +  w(i,1)*dw(j,2)* w(k,3)*fc
             dfx(3,iq) = dfx(3,iq) +  w(i,1)* w(j,2)*dw(k,3)*fc
          enddo
       enddo
    enddo
 enddo

end subroutine interpolate

!-----------------------------------------------------------------------
!+
!  Gaussian weights of a particle of width sigma at x on the lattice of
!  patch p: nodes i0(d)+1 .. i0(d)+np along dimension d. inside is
!  false if the particle needs more than maxpts nodes across it or
!  reaches beyond the patch.
!+
!-----------------------------------------------------------------------
pure subroutine patch_stencil(mesh, p, x, sigma, np, i0, w, dw, inside)
 type(mesh_t), intent(in)  :: mesh
 integer,      intent(in)  :: p
 real(dp),     intent(in)  :: x(3), sigma
 integer,      intent(out) :: np, i0(3)
 real(dp),     intent(out) :: w(maxpts,3), dw(maxpts,3)
 logical,      intent(out) :: inside
 real(dp) :: h, s
 integer  :: d

 h  = mesh%dx/2**mesh%level(p)
 np = 2*ceiling(5._dp*sigma/h)
 inside = np <= maxpts
 if (.not.inside) return
 do d = 1, 3
    s = (x(d) - mesh%xmin(d))/h - mesh%lo(d,p)
    call gaussian(s - floor(s), h, sigma/h, np, w(1:np,d), dw(1:np,d))
    i0(d) = floor(s) - np/2 + 1
 enddo
 inside = all(i0 >= 0 .and. i0 + np <= mesh%n)

end subroutine patch_stencil

!-----------------------------------------------------------------------
!+
!  Average of the fields f over a particle of width sigma at x, fx, and
!  its gradient dfx, by the sum on the nodes of the finest patch that
!  holds the particle; or (transpose) add to fadd the transpose of
!  that average applied to fx, per unit volume of a cell of the root
!+
!-----------------------------------------------------------------------
subroutine average_patch(mesh, x, sigma, nq, transpose, f, fadd, fx, dfx)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: x(3), sigma
 integer,      intent(in)    :: nq
 logical,      intent(in)    :: transpose
 real(dp),     intent(in)    :: f(:,:,:,:)
 real(dp),     intent(inout) :: fadd(:,:,:,:), fx(nq), dfx(3,nq)
 integer  :: np, i0(3), p, l, i, j, k, lin, io, jo, ko, n
 real(dp) :: w(maxpts,3), dw(maxpts,3), wt
 logical  :: inside

 n = mesh%n
 inside = .false.
 search: do l = maxval(mesh%level), 0, -1
    do p = 1, mesh%npatch
       if (mesh%level(p) /= l) cycle
       call patch_stencil(mesh, p, x, sigma, np, i0, w, dw, inside)
       if (inside) exit search
    enddo
 enddo search
 if (.not.inside) error stop 'particle_mesh: no patch holds the particle'
 if (.not.transpose) then
    fx  = 0._dp
    dfx = 0._dp
 endif
 do k = 1, np
    do j = 1, np
       do i = 1, np
          ! the node that carries the value here
          lin = mesh%own(i0(1) + i + n*(i0(2) + j - 1 + n*(i0(3) + k - 1 + (p - 1)*n)))
          io  = modulo(lin - 1, n) + 1
          jo  = modulo((lin - 1)/n, n) + 1
          ko  = (lin - 1)/n**2 + 1
          wt  = w(i,1)*w(j,2)*w(k,3)
          if (transpose) then
             fadd(io,jo,ko,1:nq) = fadd(io,jo,ko,1:nq) + wt*fx/mesh%dx**3
          else
             fx = fx + wt*f(io,jo,ko,1:nq)
             dfx(1,:) = dfx(1,:) + dw(i,1)* w(j,2)* w(k,3)*f(io,jo,ko,1:nq)
             dfx(2,:) = dfx(2,:) +  w(i,1)*dw(j,2)* w(k,3)*f(io,jo,ko,1:nq)
             dfx(3,:) = dfx(3,:) +  w(i,1)* w(j,2)*dw(k,3)*f(io,jo,ko,1:nq)
          endif
       enddo
    enddo
 enddo

end subroutine average_patch

!-----------------------------------------------------------------------
!+
!  Add to the fields fadd the densities of the quantities fx carried by a
!  Gaussian particle of width sigma at x, at every node within five
!  widths that is not covered (the Gaussian less its value at five
!  widths in each dimension, so that it is continuous); or (transpose) the transpose of that
!  applied to f, times the volume of a cell of the root, in fx, with
!  its gradient with respect to x in dfx
!+
!-----------------------------------------------------------------------
subroutine density_patches(mesh, x, sigma, nq, transpose, f, fadd, fx, dfx)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: x(3), sigma
 integer,      intent(in)    :: nq
 logical,      intent(in)    :: transpose
 real(dp),     intent(in)    :: f(:,:,:,:)
 real(dp),     intent(inout) :: fadd(:,:,:,:), fx(nq), dfx(3,nq)
 real(dp), parameter :: sqrt2pi = 2.5066282746310005024157652848110_dp
 real(dp), parameter :: edge = exp(-12.5_dp)   ! the Gaussian at five widths
 real(dp), allocatable :: g(:,:), dg(:,:)
 real(dp) :: h, s, dv
 integer  :: n, p, d, i, j, k, kk, a(3), b(3)

 n  = mesh%n
 dv = mesh%dx**3
 allocate(g(n,3), dg(n,3))
 if (transpose) then
    fx  = 0._dp
    dfx = 0._dp
 endif
 do p = 1, mesh%npatch
    h = mesh%dx/2**mesh%level(p)
    do d = 1, 3
       s = (x(d) - mesh%xmin(d))/h - mesh%lo(d,p)       ! position in units of the spacing, node 1 at 0
       a(d) = max(1, ceiling(s - 5._dp*sigma/h) + 1)
       b(d) = min(n, floor(s + 5._dp*sigma/h) + 1)
       do i = a(d), b(d)
          g(i,d)  = exp(-0.5_dp*((i - 1 - s)*h/sigma)**2)
          dg(i,d) = (i - 1 - s)*h/sigma**2*g(i,d)/(sqrt2pi*sigma)
          g(i,d)  = (g(i,d) - edge)/(sqrt2pi*sigma)
       enddo
    enddo
    if (any(a > b)) cycle
    do k = a(3), b(3)
       kk = k + (p - 1)*n
       do j = a(2), b(2)
          do i = a(1), b(1)
             if (mesh%vol(i,j,kk) == 0._dp) cycle
             if (transpose) then
                fx = fx + g(i,1)*g(j,2)*g(k,3)*dv*f(i,j,kk,1:nq)
                dfx(1,:) = dfx(1,:) + dg(i,1)* g(j,2)* g(k,3)*dv*f(i,j,kk,1:nq)
                dfx(2,:) = dfx(2,:) +  g(i,1)*dg(j,2)* g(k,3)*dv*f(i,j,kk,1:nq)
                dfx(3,:) = dfx(3,:) +  g(i,1)* g(j,2)*dg(k,3)*dv*f(i,j,kk,1:nq)
             else
                fadd(i,j,kk,1:nq) = fadd(i,j,kk,1:nq) + g(i,1)*g(j,2)*g(k,3)*fx
             endif
          enddo
       enddo
    enddo
 enddo
 deallocate(g, dg)

end subroutine density_patches

end module particle_mesh
