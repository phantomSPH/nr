!--------------------------------------------------------------------------!
! NR code — Fortran bindings to the generated ADM-TT constraint kernel
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module admtt_c
!
! iso_c_binding interfaces to src/generated/admtt_kernel.c, which is
! written by scripts/emit_admtt_kernel.py. Symmetric pairs are packed as
! xx,xy,xz,yy,yz,zz; dg(a,k) is the derivative of metric component a
! along k and d2g(a,kl) its second derivative along the packed pair kl.
! Derivatives returned by the kernel are with respect to the stored
! numbers.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: iso_c_binding
!
 use iso_c_binding, only: c_double
 implicit none

 integer, parameter :: ninput = 69   ! number of kernel inputs: g, dg, d2g, dv, pi

 public :: admtt_constraints, admtt_jacobian, ninput

 private

 interface
  ! con = (H, -H_i): the Hamiltonian and momentum constraint densities
  subroutine admtt_constraints(g, dg, d2g, dv, pim, con) bind(c, name='admtt_constraints')
   import :: c_double
   real(c_double), intent(in)  :: g(6), dg(6,3), d2g(6,6), dv(3), pim(6)
   real(c_double), intent(out) :: con(4)
  end subroutine admtt_constraints

  ! jac(a,q): derivative of con(a) with respect to input q, the inputs being
  ! the stored components of g, dg, d2g, dv and pim in that order
  subroutine admtt_jacobian(g, dg, d2g, dv, pim, jac) bind(c, name='admtt_jacobian')
   import :: c_double
   real(c_double), intent(in)  :: g(6), dg(6,3), d2g(6,6), dv(3), pim(6)
   real(c_double), intent(out) :: jac(4,69)
  end subroutine admtt_jacobian
 end interface

end module admtt_c
