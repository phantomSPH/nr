!--------------------------------------------------------------------------!
! NR code — C bindings for the GHG kernels
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module ghg_c
!
! iso_c_binding interfaces to the generated 3+1 GHG pointwise RHS and
! constraint kernels (src/generated/evolve_ghg_rhs.c).
!
! The C kernels declare du[nvar][3] and d2g[6][3][3] (row-major), which
! correspond to Fortran arrays du(3,nvar) and d2g(3,3,6). Second-derivative
! arrays are symmetric in their two derivative indices, so d2g(:,:,c),
! d2alpha and d2beta(:,:,i) need no reordering.
!
! :References: Brown (2011) PRD 84, 124012
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: iso_c_binding
!
 use iso_c_binding, only: c_double, c_int
 implicit none

 public :: ghg_rhs_point
 public :: ghg_constraints_point

 private

 interface
  subroutine ghg_rhs_point(state, du, d2g, d2alpha, d2beta, matter, kappa, &
       lapse_gauge, harmonic_f, prescribed_dalpha_dt, rhs) bind(c, name='ghg_rhs_point')
   import c_double, c_int
   real(c_double), intent(in) :: state(20), du(3, 20), d2g(3, 3, 6), d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3), matter(10)
   real(c_double), intent(in), value :: kappa, harmonic_f, prescribed_dalpha_dt
   integer(c_int), intent(in), value :: lapse_gauge
   real(c_double), intent(out) :: rhs(20)
  end subroutine ghg_rhs_point
  !
  ! constraints: H, M_i, C_perp, C^i
  !
  subroutine ghg_constraints_point(state, du, d2g, matter, con) bind(c, name='ghg_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(20), du(3, 20), d2g(3, 3, 6), matter(10)
   real(c_double), intent(out) :: con(8)
  end subroutine ghg_constraints_point
 end interface

end module ghg_c
