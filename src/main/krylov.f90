!--------------------------------------------------------------------------!
! NR code — matrix-free Krylov solvers
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module krylov
!
! Restarted GMRES for a linear operator given as a routine. It knows
! nothing about the problem: the caller passes its own data through an
! unlimited polymorphic context argument.
!
! :References: Saad & Schultz (1986), SIAM J. Sci. Stat. Comput. 7, 856
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 abstract interface
    ! y = A x
    subroutine operator_func(n, ctx, x, y)
     import :: dp
     integer,  intent(in)    :: n
     class(*), intent(inout) :: ctx
     real(dp), intent(in)    :: x(n)
     real(dp), intent(out)   :: y(n)
    end subroutine operator_func
 end interface

 public :: gmres, operator_func

 private

contains

!-----------------------------------------------------------------------
!+
!  Solve A x = b by GMRES restarted every mrestart iterations, starting
!  from the x supplied. Converged (ierr = 0) when |b - A x| < tol |b|.
!  The operator may itself call this routine.
!+
!-----------------------------------------------------------------------
recursive subroutine gmres(n, matvec, ctx, b, x, tol, maxit, mrestart, niter, ierr)
 integer,  intent(in)    :: n, maxit, mrestart
 procedure(operator_func) :: matvec
 class(*), intent(inout) :: ctx
 real(dp), intent(in)    :: b(n), tol
 real(dp), intent(inout) :: x(n)
 integer,  intent(out)   :: niter, ierr
 real(dp), allocatable :: v(:,:), w(:)
 real(dp) :: hess(mrestart+1,mrestart), cs(mrestart), sn(mrestart), g(mrestart+1), y(mrestart)
 real(dp) :: bnorm, rnorm, tmp
 integer  :: i, j, k

 allocate(v(n,mrestart+1), w(n))
 bnorm = sqrt(dot_product(b, b))
 niter = 0
 ierr  = 0
 if (bnorm <= 0._dp) then
    x = 0._dp
    return
 endif
 ierr = 1
 do while (niter < maxit)
    call matvec(n, ctx, x, w)
    w = b - w
    rnorm = sqrt(dot_product(w, w))
    if (rnorm < tol*bnorm) then
       ierr = 0
       exit
    endif
    v(:,1) = w/rnorm
    g      = 0._dp
    g(1)   = rnorm
    k      = 0
    do j = 1, mrestart
       niter = niter + 1
       k     = j
       call matvec(n, ctx, v(:,j), w)
       ! modified Gram-Schmidt
       do i = 1, j
          hess(i,j) = dot_product(w, v(:,i))
          w = w - hess(i,j)*v(:,i)
       enddo
       hess(j+1,j) = sqrt(dot_product(w, w))
       if (hess(j+1,j) > 0._dp) v(:,j+1) = w/hess(j+1,j)
       ! apply the previous rotations to the new column, then a new one
       do i = 1, j - 1
          tmp         = cs(i)*hess(i,j) + sn(i)*hess(i+1,j)
          hess(i+1,j) = -sn(i)*hess(i,j) + cs(i)*hess(i+1,j)
          hess(i,j)   = tmp
       enddo
       tmp       = sqrt(hess(j,j)**2 + hess(j+1,j)**2)
       cs(j)     = hess(j,j)/tmp
       sn(j)     = hess(j+1,j)/tmp
       hess(j,j) = tmp
       g(j+1)    = -sn(j)*g(j)
       g(j)      = cs(j)*g(j)
       if (abs(g(j+1)) < tol*bnorm .or. niter >= maxit) exit
    enddo
    ! back substitution and update of the solution
    do i = k, 1, -1
       y(i) = (g(i) - dot_product(hess(i,i+1:k), y(i+1:k)))/hess(i,i)
    enddo
    x = x + matmul(v(:,1:k), y(1:k))
 enddo
 deallocate(v, w)

end subroutine gmres

end module krylov
