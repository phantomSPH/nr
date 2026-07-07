!--------------------------------------------------------------------------!
! NR code — C binding for vacuum GHG RHS kernel
!--------------------------------------------------------------------------!
module ghg_c
!
! iso_c_binding wrapper for src/generated/evolve_ghg_rhs.c
!
! Fortran stores arrays column-major (first index fastest); the C kernel
! declares du[NVAR][3], d2g[6][3][3], d2beta[3][3][3] which are row-major
! (last index fastest). See bssn_c.f90 / z4c_c.f90 for the transpose fix.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, ghg_layout, iso_c_binding
!
 use kinds, only: dp
 use ghg_layout, only: ghg_nvar
 use iso_c_binding, only: c_double
 implicit none

 public :: ghg_rhs_point
 public :: ghg_constraints_point

 private

 interface
  subroutine ghg_rhs_point_c(state, du, d2g, d2alpha, d2beta, kappa, rhs) &
       bind(c, name='ghg_rhs_point')
   import c_double
   real(c_double), intent(in) :: state(20)
   real(c_double), intent(in) :: du(3, 20)
   real(c_double), intent(in) :: d2g(3, 3, 6)
   real(c_double), intent(in) :: d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3)
   real(c_double), intent(in), value :: kappa
   real(c_double), intent(out) :: rhs(20)
  end subroutine ghg_rhs_point_c

  subroutine ghg_constraints_point_c(state, du, d2g, d2alpha, Cperp, Cvec, hamiltonian, momentum) &
       bind(c, name='ghg_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(20)
   real(c_double), intent(in) :: du(3, 20)
   real(c_double), intent(in) :: d2g(3, 3, 6)
   real(c_double), intent(in) :: d2alpha(3, 3)
   real(c_double), intent(out) :: Cperp
   real(c_double), intent(out) :: Cvec(3)
   real(c_double), intent(out) :: hamiltonian
   real(c_double), intent(out) :: momentum(3)
  end subroutine ghg_constraints_point_c
 end interface

contains

!----------------------------------------------------------------
!+
!  Vacuum GHG RHS at a point via generated C kernel
!+
!----------------------------------------------------------------
subroutine ghg_rhs_point(state, du, d2g, d2alpha, d2beta, kappa, rhs)
 real(dp), intent(in) :: state(ghg_nvar)
 real(dp), intent(in) :: du(ghg_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2alpha(3, 3)
 real(dp), intent(in) :: d2beta(3, 3, 3)
 real(dp), intent(in) :: kappa
 real(dp), intent(out) :: rhs(ghg_nvar)
 real(c_double) :: sc(ghg_nvar), duc(3, ghg_nvar), d2gc(3, 3, 6)
 real(c_double) :: d2ac(3, 3), d2bc(3, 3, 3), rc(ghg_nvar)
 integer :: i, j, k

 sc = real(state, kind=c_double)
 call transpose_du(du, duc)
 call transpose_d2g(d2g, d2gc)
 d2ac = transpose(real(d2alpha, kind=c_double))
 do i = 1, 3
    do j = 1, 3
       do k = 1, 3
          d2bc(k, j, i) = real(d2beta(i, j, k), kind=c_double)
       enddo
    enddo
 enddo
 call ghg_rhs_point_c(sc, duc, d2gc, d2ac, d2bc, real(kappa, kind=c_double), rc)
 rhs = real(rc, kind=dp)

end subroutine ghg_rhs_point

!----------------------------------------------------------------
!+
!  GHG constraint fields at a point
!+
!----------------------------------------------------------------
subroutine ghg_constraints_point(state, du, d2g, d2alpha, Cperp, Cvec, hamiltonian, momentum)
 real(dp), intent(in) :: state(ghg_nvar)
 real(dp), intent(in) :: du(ghg_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2alpha(3, 3)
 real(dp), intent(out) :: Cperp
 real(dp), intent(out) :: Cvec(3)
 real(dp), intent(out) :: hamiltonian
 real(dp), intent(out) :: momentum(3)
 real(c_double) :: sc(ghg_nvar), duc(3, ghg_nvar), d2gc(3, 3, 6), d2ac(3, 3)
 real(c_double) :: cp, cv(3), hc, mc(3)

 sc = real(state, kind=c_double)
 call transpose_du(du, duc)
 call transpose_d2g(d2g, d2gc)
 d2ac = transpose(real(d2alpha, kind=c_double))
 call ghg_constraints_point_c(sc, duc, d2gc, d2ac, cp, cv, hc, mc)
 Cperp = real(cp, kind=dp)
 Cvec = real(cv, kind=dp)
 hamiltonian = real(hc, kind=dp)
 momentum = real(mc, kind=dp)

end subroutine ghg_constraints_point

!----------------------------------------------------------------
!+
!  Reorder du(nvar,3) into du(3,nvar) for C row-major layout
!+
!----------------------------------------------------------------
subroutine transpose_du(du, duc)
 real(dp), intent(in) :: du(ghg_nvar, 3)
 real(c_double), intent(out) :: duc(3, ghg_nvar)
 integer :: iv, d

 do iv = 1, ghg_nvar
    do d = 1, 3
       duc(d, iv) = real(du(iv, d), kind=c_double)
    enddo
 enddo

end subroutine transpose_du

!----------------------------------------------------------------
!+
!  Reorder d2g(6,3,3) into d2g(3,3,6) for C row-major layout
!+
!----------------------------------------------------------------
subroutine transpose_d2g(d2g, d2gc)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(c_double), intent(out) :: d2gc(3, 3, 6)
 integer :: c, k, l

 do c = 1, 6
    do k = 1, 3
       do l = 1, 3
          d2gc(l, k, c) = real(d2g(c, k, l), kind=c_double)
       enddo
    enddo
 enddo

end subroutine transpose_d2g

end module ghg_c
