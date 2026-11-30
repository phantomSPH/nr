!--------------------------------------------------------------------------!
! NR code — transverse-traceless projection on a periodic mesh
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
! Symmetric tensors are stored as s(:,:,:,6) in the order
! xx, xy, xz, yy, yz, zz.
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
 use mesh_fd, only: mesh_t, mesh_symbols
 use utils_dft, only: dft_3d
 implicit none

 ! position of component (i,j) in the packed storage, and the weight of
 ! each packed component in a full contraction a_ij b_ij
 integer,  parameter :: ipack(3,3) = reshape((/1,2,3, 2,4,5, 3,5,6/), (/3,3/))
 real(dp), parameter :: wpack(6)   = (/1._dp, 2._dp, 2._dp, 1._dp, 2._dp, 1._dp/)

 public :: tt_project, poisson_periodic, poisson_periodic_pair, tensor_dot, ipack, wpack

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
