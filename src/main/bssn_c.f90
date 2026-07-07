!--------------------------------------------------------------------------!
! NR code — C binding for vacuum BSSN RHS kernel
!--------------------------------------------------------------------------!
module bssn_c
!
! iso_c_binding wrapper for src/generated/evolve_bssn_rhs.c
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, bssn_layout, iso_c_binding
!
 use kinds, only: dp
 use bssn_layout, only: bssn_nvar
 use iso_c_binding, only: c_double
 implicit none

 public :: bssn_rhs_point
 public :: bssn_constraints_point

 private

 interface
  ! bind(c) dummy bounds must be literal integers (not imported parameters)
  subroutine bssn_rhs_point_c(state, du, d2g, d2chi, eta_shift, rhs) bind(c, name='bssn_rhs_point')
   import c_double
   real(c_double), intent(in) :: state(21)
   real(c_double), intent(in) :: du(21, 3)
   real(c_double), intent(in) :: d2g(6, 3, 3)
   real(c_double), intent(in) :: d2chi(3, 3)
   real(c_double), intent(in), value :: eta_shift
   real(c_double), intent(out) :: rhs(21)
  end subroutine bssn_rhs_point_c

  subroutine bssn_constraints_point_c(state, du, d2g, d2chi, hamiltonian, momentum) &
       bind(c, name='bssn_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(21)
   real(c_double), intent(in) :: du(21, 3)
   real(c_double), intent(in) :: d2g(6, 3, 3)
   real(c_double), intent(in) :: d2chi(3, 3)
   real(c_double), intent(out) :: hamiltonian
   real(c_double), intent(out) :: momentum(3)
  end subroutine bssn_constraints_point_c
 end interface

contains

!----------------------------------------------------------------
!+
!  Vacuum chi-BSSN RHS at a point via generated C kernel
!+
!----------------------------------------------------------------
subroutine bssn_rhs_point(state, du, d2g, d2chi, eta_shift, rhs)
 real(dp), intent(in) :: state(bssn_nvar)
 real(dp), intent(in) :: du(bssn_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2chi(3, 3)
 real(dp), intent(in) :: eta_shift
 real(dp), intent(out) :: rhs(bssn_nvar)
 real(c_double) :: sc(bssn_nvar), duc(bssn_nvar, 3), d2gc(6, 3, 3), d2chic(3, 3), rc(bssn_nvar)

 sc = real(state, kind=c_double)
 duc = real(du, kind=c_double)
 d2gc = real(d2g, kind=c_double)
 d2chic = real(d2chi, kind=c_double)
 call bssn_rhs_point_c(sc, duc, d2gc, d2chic, real(eta_shift, kind=c_double), rc)
 rhs = real(rc, kind=dp)

end subroutine bssn_rhs_point

!----------------------------------------------------------------
!+
!  Vacuum 3+1 Hamiltonian and momentum constraints at a point
!+
!----------------------------------------------------------------
subroutine bssn_constraints_point(state, du, d2g, d2chi, hamiltonian, momentum)
 real(dp), intent(in) :: state(bssn_nvar)
 real(dp), intent(in) :: du(bssn_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2chi(3, 3)
 real(dp), intent(out) :: hamiltonian
 real(dp), intent(out) :: momentum(3)
 real(c_double) :: sc(bssn_nvar), duc(bssn_nvar, 3), d2gc(6, 3, 3), d2chic(3, 3)
 real(c_double) :: hc, mc(3)

 sc = real(state, kind=c_double)
 duc = real(du, kind=c_double)
 d2gc = real(d2g, kind=c_double)
 d2chic = real(d2chi, kind=c_double)
 call bssn_constraints_point_c(sc, duc, d2gc, d2chic, hc, mc)
 hamiltonian = real(hc, kind=dp)
 momentum = real(mc, kind=dp)

end subroutine bssn_constraints_point

end module bssn_c
