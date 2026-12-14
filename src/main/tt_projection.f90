!--------------------------------------------------------------------------!
! NR code — transverse-traceless projection of tensors on a mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module tt_projection
!
! Spectral operations on symmetric tensor and scalar fields on a periodic
! mesh, built from the Fourier symbols of the finite-difference stencils:
!
!  - projection of a symmetric tensor onto its transverse-traceless part,
!    which is exactly idempotent, trace-free, and divergence-free under
!    the centred gradient of mesh_fd;
!  - solution of the discrete Poisson equation.
!
! Modes that the centred gradient cannot see (the mean and the Nyquist
! modes) are removed by the projector, and the mean is removed by the
! Poisson solver.
!
! On an isolated mesh or on nested patches there are no symbols, and the
! transverse-traceless part is found in real space,
!
!   P s = T s - G v ,   K v = D.(T s) ,
!
! with T the removal of the trace, G v the symmetric trace-free gradient
! of a vector and D. the divergence, both with the centred gradient of
! mesh_fd, and K v = [Laplacian(v) + grad div v / 3]/2 with the compact
! second derivatives of mesh_fd. K is D.G to the order of the stencils,
! not exactly: with D.G itself the result would be divergence-free to
! round-off, but D.G does not see the shortest waves and its solve
! takes hundreds of iterations. So P s is trace-free exactly and
! divergence-free to the order of the stencils. This module supplies
! T, G, D. and K, each of which can be applied transposed; the solve for
! v belongs to the caller, which has the preconditioner. P is not
! symmetric where the gradient is not antisymmetric (the edge of the
! mesh and the edges of patches); its transpose is
!
!   P^T c = T c - T D.^T y ,   K^T y = G^T T c .
!
! Symmetric tensors are stored as s(:,:,:,6) in the order
! xx, xy, xz, yy, yz, zz. Transposes are with respect to the full
! contraction a_ij b_ij.
!
! :References: notes D3 (nrsph repository, docs/d3_tt_projection.tex)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, utils_dft (from Phantom)
!
 use kinds,   only: dp
 use mesh_fd, only: mesh_t, mesh_symbols, mesh_gradient, mesh_laplacian, mesh_second, mesh_nk
 use utils_dft, only: dft_3d
 implicit none

 ! position of component (i,j) in the packed storage, and the weight of
 ! each packed component in a full contraction a_ij b_ij
 integer,  parameter :: ipack(3,3) = reshape((/1,2,3, 2,4,5, 3,5,6/), (/3,3/))
 real(dp), parameter :: wpack(6)   = (/1._dp, 2._dp, 2._dp, 1._dp, 2._dp, 1._dp/)

 public :: tt_project, poisson_periodic, poisson_periodic_pair, tensor_dot, ipack, wpack
 public :: remove_trace, symmetric_gradient, tensor_divergence, longitudinal_operator

 private

contains

!-----------------------------------------------------------------------
!+
!  Magnitude of the wavenumber, in units of the fundamental, of Fourier
!  index i on a mesh of n points
!+
!-----------------------------------------------------------------------
pure integer function fold(i, n)
 integer, intent(in) :: i, n

 fold = min(i - 1, n - i + 1)

end function fold

!-----------------------------------------------------------------------
!+
!  Replace the symmetric tensor field s by its transverse-traceless part,
!  band-limited to wavenumbers below mesh%kfilter times the Nyquist
!  wavenumber in each direction. The band limit is itself a projection
!  that commutes with the transverse-traceless one.
!+
!-----------------------------------------------------------------------
subroutine tt_project(mesh, s)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(inout) :: s(:,:,:,:)
 complex(dp), allocatable :: sk(:,:,:,:)
 real(dp) :: dsym(mesh%n), lsym(mesh%n), d(3)
 integer  :: i, j, k, ic, n

 n = mesh%n
 allocate(sk(n,n,n,6))
 do ic = 1, 6
    sk(:,:,:,ic) = cmplx(s(:,:,:,ic), 0._dp, kind=dp)
    call dft_3d(sk(:,:,:,ic), -1)
 enddo
 call mesh_symbols(mesh, dsym, lsym)
 !$omp parallel do default(shared) private(i,j,k,d)
 do k = 1, n
    do j = 1, n
       do i = 1, n
          if (max(fold(i, n), fold(j, n), fold(k, n)) > mesh%kfilter*(n/2)) then
             sk(i,j,k,:) = (0._dp, 0._dp)      ! outside the band kept
          else
             d = (/dsym(i), dsym(j), dsym(k)/)
             call project_mode(d, mesh%dx, sk(i,j,k,:))
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do
 do ic = 1, 6
    call dft_3d(sk(:,:,:,ic), +1)
    s(:,:,:,ic) = real(sk(:,:,:,ic), kind=dp)/real(n, dp)**3
 enddo
 deallocate(sk)

end subroutine tt_project

!-----------------------------------------------------------------------
!+
!  Transverse-traceless part of one Fourier mode,
!  s_ij -> P_ik s_kl P_lj - P_ij (P_kl s_kl)/2,  P_ij = delta_ij - d_i d_j/d^2
!  where d is the symbol of the gradient. Modes with d = 0 are removed.
!+
!-----------------------------------------------------------------------
pure subroutine project_mode(d, dx, s)
 real(dp),    intent(in)    :: d(3), dx
 complex(dp), intent(inout) :: s(6)
 real(dp), parameter :: tiny_d2 = 1.e-20_dp
 real(dp)    :: d2, p(3,3)
 complex(dp) :: full(3,3), ps(3,3), trace
 integer     :: i, j

 d2 = dot_product(d, d)
 if (d2*dx**2 < tiny_d2) then
    s = (0._dp, 0._dp)
    return
 endif
 do j = 1, 3
    do i = 1, 3
       p(i,j)    = -d(i)*d(j)/d2
       full(i,j) = s(ipack(i,j))
    enddo
    p(j,j) = p(j,j) + 1._dp
 enddo
 ps = matmul(p, matmul(full, p))
 trace = ps(1,1) + ps(2,2) + ps(3,3)
 do j = 1, 3
    do i = 1, j
       s(ipack(i,j)) = ps(i,j) - 0.5_dp*p(i,j)*trace
    enddo
 enddo

end subroutine project_mode

!-----------------------------------------------------------------------
!+
!  Remove the trace of the packed symmetric tensor s
!+
!-----------------------------------------------------------------------
subroutine remove_trace(s)
 real(dp), intent(inout) :: s(:,:,:,:)
 integer :: k

 !$omp parallel do default(shared) private(k)
 do k = 1, size(s, 3)
    call remove_trace_plane(s(:,:,k,1), s(:,:,k,4), s(:,:,k,6))
 enddo
 !$omp end parallel do

end subroutine remove_trace

!-----------------------------------------------------------------------
!+
!  Remove a third of their sum from the three diagonal components
!+
!-----------------------------------------------------------------------
pure subroutine remove_trace_plane(sxx, syy, szz)
 real(dp), intent(inout) :: sxx(:,:), syy(:,:), szz(:,:)
 real(dp) :: third(size(sxx,1),size(sxx,2))

 third = (sxx + syy + szz)/3._dp
 sxx = sxx - third
 syy = syy - third
 szz = szz - third

end subroutine remove_trace_plane

!-----------------------------------------------------------------------
!+
!  Symmetric gradient of the vector v as a packed tensor,
!  t_ij = (d_i v_j + d_j v_i)/2, less its trace if tracefree. The
!  gradient is that of mesh_fd for a field falling off as r^-power,
!  or its transpose.
!+
!-----------------------------------------------------------------------
subroutine symmetric_gradient(mesh, v, power, transpose, tracefree, t)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: v(:,:,:,:), power
 logical,      intent(in)  :: transpose, tracefree
 real(dp),     intent(out) :: t(:,:,:,:)
 real(dp), allocatable :: d(:,:,:)
 integer :: i, j

 allocate(d(mesh%n,mesh%n,mesh_nk(mesh)))
 t = 0._dp
 do j = 1, 3
    do i = 1, 3
       call mesh_gradient(mesh, v(:,:,:,j), i, d, power, transpose)   ! d_i v_j
       t(:,:,:,ipack(i,j)) = t(:,:,:,ipack(i,j)) + merge(1._dp, 0.5_dp, i == j)*d
    enddo
 enddo
 deallocate(d)
 if (tracefree) call remove_trace(t)

end subroutine symmetric_gradient

!-----------------------------------------------------------------------
!+
!  Divergence of the packed symmetric tensor t, dv_i = d_j t_ij, less
!  d_i t_kk/3 if tracefree (the divergence of t without its trace). The
!  gradient is that of mesh_fd for a field falling off as r^-power, or
!  its transpose.
!+
!-----------------------------------------------------------------------
subroutine tensor_divergence(mesh, t, power, transpose, tracefree, dv)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: t(:,:,:,:), power
 logical,      intent(in)  :: transpose, tracefree
 real(dp),     intent(out) :: dv(:,:,:,:)
 real(dp), allocatable :: d(:,:,:), trace(:,:,:)
 integer :: i, j

 allocate(d(mesh%n,mesh%n,mesh_nk(mesh)))
 dv = 0._dp
 do i = 1, 3
    do j = 1, 3
       call mesh_gradient(mesh, t(:,:,:,ipack(i,j)), j, d, power, transpose)
       dv(:,:,:,i) = dv(:,:,:,i) + d
    enddo
 enddo
 if (tracefree) then
    allocate(trace(mesh%n,mesh%n,mesh_nk(mesh)))
    trace = (t(:,:,:,1) + t(:,:,:,4) + t(:,:,:,6))/3._dp
    do i = 1, 3
       call mesh_gradient(mesh, trace, i, d, power, transpose)
       dv(:,:,:,i) = dv(:,:,:,i) - d
    enddo
    deallocate(trace)
 endif
 deallocate(d)

end subroutine tensor_divergence

!-----------------------------------------------------------------------
!+
!  The operator of the longitudinal part of a tensor falling off as
!  r^-power applied to the vector v, or its transpose: the divergence
!  of the symmetric trace-free gradient of v,
!  [Laplacian(v_i) + d_i d_k v_k / 3]/2, with the compact second
!  derivatives of mesh_fd
!+
!-----------------------------------------------------------------------
subroutine longitudinal_operator(mesh, power, transpose, v, out)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: power, v(:,:,:,:)
 logical,      intent(in)  :: transpose
 real(dp),     intent(out) :: out(:,:,:,:)
 real(dp), allocatable :: d(:,:,:)
 integer :: j, k

 allocate(d(mesh%n,mesh%n,mesh_nk(mesh)))
 do j = 1, 3
    call mesh_laplacian(mesh, v(:,:,:,j), out(:,:,:,j), power - 1._dp, transpose)
    do k = 1, 3
       call mesh_second(mesh, v(:,:,:,k), j, k, d, power - 1._dp, transpose)
       out(:,:,:,j) = out(:,:,:,j) + d/3._dp
    enddo
 enddo
 out = 0.5_dp*out
 deallocate(d)

end subroutine longitudinal_operator

!-----------------------------------------------------------------------
!+
!  Solve the discrete Poisson equation  Laplacian(u) = f  with the
!  Laplacian of mesh_fd; the mean of u is zero and the mean of f is
!  ignored
!+
!-----------------------------------------------------------------------
subroutine poisson_periodic(mesh, f, u)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f(:,:,:)
 real(dp),     intent(out) :: u(:,:,:)
 complex(dp), allocatable :: fk(:,:,:)

 allocate(fk(mesh%n,mesh%n,mesh%n))
 fk = cmplx(f, 0._dp, kind=dp)
 call poisson_complex(mesh, fk)
 u = real(fk, kind=dp)
 deallocate(fk)

end subroutine poisson_periodic

!-----------------------------------------------------------------------
!+
!  The same for two right-hand sides at the cost of one, carried as
!  the real and imaginary parts of the transforms
!+
!-----------------------------------------------------------------------
subroutine poisson_periodic_pair(mesh, f1, f2, u1, u2)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: f1(:,:,:), f2(:,:,:)
 real(dp),     intent(out) :: u1(:,:,:), u2(:,:,:)
 complex(dp), allocatable :: fk(:,:,:)

 allocate(fk(mesh%n,mesh%n,mesh%n))
 fk = cmplx(f1, f2, kind=dp)
 call poisson_complex(mesh, fk)
 u1 = real(fk, kind=dp)
 u2 = aimag(fk)
 deallocate(fk)

end subroutine poisson_periodic_pair

!-----------------------------------------------------------------------
!+
!  Replace the complex field fk by the solution of the discrete Poisson
!  equation with fk as right-hand side
!+
!-----------------------------------------------------------------------
subroutine poisson_complex(mesh, fk)
 type(mesh_t), intent(in)    :: mesh
 complex(dp),  intent(inout) :: fk(:,:,:)
 real(dp) :: dsym(mesh%n), lsym(mesh%n), lap
 integer  :: i, j, k, n

 n = mesh%n
 call dft_3d(fk, -1)
 call mesh_symbols(mesh, dsym, lsym)
 !$omp parallel do default(shared) private(i,j,k,lap)
 do k = 1, n
    do j = 1, n
       do i = 1, n
          lap = lsym(i) + lsym(j) + lsym(k)
          if (i == 1 .and. j == 1 .and. k == 1) then
             fk(i,j,k) = (0._dp, 0._dp)
          else
             fk(i,j,k) = fk(i,j,k)/(lap*real(n, dp)**3)
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do
 call dft_3d(fk, +1)

end subroutine poisson_complex

!-----------------------------------------------------------------------
!+
!  Sum over the mesh of the full contraction a_ij b_ij of two packed
!  symmetric tensor fields
!+
!-----------------------------------------------------------------------
function tensor_dot(a, b) result(dot)
 real(dp), intent(in) :: a(:,:,:,:), b(:,:,:,:)
 real(dp) :: dot
 integer  :: ic

 dot = 0._dp
 do ic = 1, 6
    dot = dot + wpack(ic)*sum(a(:,:,:,ic)*b(:,:,:,ic))
 enddo

end function tensor_dot

end module tt_projection
