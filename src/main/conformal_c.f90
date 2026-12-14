!--------------------------------------------------------------------------!
! NR code — C bindings for the conformal-formulation kernels
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module conformal_c
!
! iso_c_binding interfaces to the generated BSSN, Z4c and CCZ4 pointwise
! kernels (src/generated/evolve_{bssn,z4c,ccz4}_rhs.c), which share one
! signature, and a dispatcher selecting the kernel by formulation.
!
! The C kernels declare du[nvar][3] and d2g[6][3][3] (row-major), which
! correspond to Fortran arrays du(3,nvar) and d2g(3,3,6). Second-derivative
! arrays are symmetric in their two derivative indices, so d2g(:,:,c),
! d2chi, d2alpha and d2beta(:,:,i) need no reordering.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, conformal_layout, iso_c_binding
!
 use kinds, only: dp
 use conformal_layout, only: iconf_bssn, iconf_z4c, iconf_ccz4
 use iso_c_binding, only: c_double, c_int
 implicit none

 public :: conformal_rhs_point
 public :: conformal_constraints_point

 private

 interface
  subroutine bssn_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
       lapse_gauge, harmonic_f, prescribed_dalpha_dt, rhs) bind(c, name='bssn_rhs_point')
   import c_double, c_int
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3), matter(10), kappa(3)
   real(c_double), intent(in), value :: eta_shift, harmonic_f, prescribed_dalpha_dt
   integer(c_int), intent(in), value :: lapse_gauge
   real(c_double), intent(out) :: rhs(*)
  end subroutine bssn_rhs_c
  subroutine z4c_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
       lapse_gauge, harmonic_f, prescribed_dalpha_dt, rhs) bind(c, name='z4c_rhs_point')
   import c_double, c_int
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3), matter(10), kappa(3)
   real(c_double), intent(in), value :: eta_shift, harmonic_f, prescribed_dalpha_dt
   integer(c_int), intent(in), value :: lapse_gauge
   real(c_double), intent(out) :: rhs(*)
  end subroutine z4c_rhs_c
  subroutine ccz4_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
       lapse_gauge, harmonic_f, prescribed_dalpha_dt, rhs) bind(c, name='ccz4_rhs_point')
   import c_double, c_int
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3), matter(10), kappa(3)
   real(c_double), intent(in), value :: eta_shift, harmonic_f, prescribed_dalpha_dt
   integer(c_int), intent(in), value :: lapse_gauge
   real(c_double), intent(out) :: rhs(*)
  end subroutine ccz4_rhs_c
  subroutine bssn_constraints_c(state, du, d2g, d2chi, matter, con) bind(c, name='bssn_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), matter(10)
   real(c_double), intent(out) :: con(*)
  end subroutine bssn_constraints_c
  subroutine z4c_constraints_c(state, du, d2g, d2chi, matter, con) bind(c, name='z4c_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), matter(10)
   real(c_double), intent(out) :: con(*)
  end subroutine z4c_constraints_c
  subroutine ccz4_constraints_c(state, du, d2g, d2chi, matter, con) bind(c, name='ccz4_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(*), du(3, *), d2g(3, 3, 6), d2chi(3, 3), matter(10)
   real(c_double), intent(out) :: con(*)
  end subroutine ccz4_constraints_c
 end interface

contains

!----------------------------------------------------------------
!+
!  RHS of a conformal formulation at a point
!+
!----------------------------------------------------------------
subroutine conformal_rhs_point(form, state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, &
     eta_shift, lapse_gauge, harmonic_f, prescribed_dalpha_dt, rhs)
 integer, intent(in) :: form, lapse_gauge
 real(dp), intent(in) :: state(:), du(:, :), d2g(3, 3, 6), d2chi(3, 3), d2alpha(3, 3)
 real(dp), intent(in) :: d2beta(3, 3, 3), matter(10), kappa(3)
 real(dp), intent(in) :: eta_shift, harmonic_f, prescribed_dalpha_dt
 real(dp), intent(out) :: rhs(:)
 integer(c_int) :: gauge

 gauge = int(lapse_gauge, kind=c_int)
 select case (form)
 case (iconf_z4c)
    call z4c_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
         gauge, harmonic_f, prescribed_dalpha_dt, rhs)
 case (iconf_ccz4)
    call ccz4_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
         gauge, harmonic_f, prescribed_dalpha_dt, rhs)
 case default
    call bssn_rhs_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, kappa, eta_shift, &
         gauge, harmonic_f, prescribed_dalpha_dt, rhs)
 end select

end subroutine conformal_rhs_point

!----------------------------------------------------------------
!+
!  Constraints of a conformal formulation at a point: H, M^i and, for
!  Z4c and CCZ4, Theta and Z^i = gt^ij Z_j
!+
!----------------------------------------------------------------
subroutine conformal_constraints_point(form, state, du, d2g, d2chi, matter, con)
 integer, intent(in) :: form
 real(dp), intent(in) :: state(:), du(:, :), d2g(3, 3, 6), d2chi(3, 3), matter(10)
 real(dp), intent(out) :: con(:)

 select case (form)
 case (iconf_z4c)
    call z4c_constraints_c(state, du, d2g, d2chi, matter, con)
 case (iconf_ccz4)
    call ccz4_constraints_c(state, du, d2g, d2chi, matter, con)
 case default
    call bssn_constraints_c(state, du, d2g, d2chi, matter, con)
 end select

end subroutine conformal_constraints_point

end module conformal_c
