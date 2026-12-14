!--------------------------------------------------------------------------!
! NR code — trivial Fortran/C mixed-link smoke test
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module add_dp
!
! Double-precision add for Fortran/C mixed-link smoke tests.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, iso_c_binding
!
 use kinds, only: dp
 use iso_c_binding, only: c_double
 implicit none

 interface
  function add_dp_c(a, b) bind(c, name='add_dp_c') result(c)
   import c_double
   real(c_double), intent(in), value :: a, b
   real(c_double) :: c
  end function add_dp_c
 end interface

contains

!----------------------------------------------------------------
!+
!  Fortran double-precision add
!+
!----------------------------------------------------------------
pure function add_dp_fortran(a, b) result(c)
 real(dp), intent(in) :: a, b
 real(dp) :: c

 c = a + b

end function add_dp_fortran

!----------------------------------------------------------------
!+
!  Call C double-precision add via iso_c_binding
!+
!----------------------------------------------------------------
function add_dp_via_c(a, b) result(c)
 real(dp), intent(in) :: a, b
 real(dp) :: c

 c = add_dp_c(real(a, kind=c_double), real(b, kind=c_double))

end function add_dp_via_c

end module add_dp
