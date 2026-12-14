!--------------------------------------------------------------------------!
! NR code — small matrix utilities
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module matrix_utils
!
! Low-level utilities for small matrices (e.g. the inverse of a spatial
! metric). Symmetric 3x3 matrices are given either as a full (3,3) array or
! packed as (xx, xy, xz, yy, yz, zz)
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 interface invert_sym3
  module procedure invert_sym3_packed, invert_sym3_full
 end interface invert_sym3

 public :: invert_sym3
 public :: det3

 private

contains

!----------------------------------------------------------------
!+
!  Inverse of a symmetric 3x3 matrix packed as (xx, xy, xz, yy, yz, zz)
!+
!----------------------------------------------------------------
pure subroutine invert_sym3_packed(g, gi)
 real(dp), intent(in) :: g(6)
 real(dp), intent(out) :: gi(6)
 real(dp) :: det

 det = g(1)*(g(4)*g(6) - g(5)*g(5)) - g(2)*(g(2)*g(6) - g(5)*g(3)) &
     + g(3)*(g(2)*g(5) - g(4)*g(3))
 if (abs(det) < 1.d-30) det = 1.d-30
 gi(1) = (g(4)*g(6) - g(5)*g(5)) / det
 gi(2) = (g(3)*g(5) - g(2)*g(6)) / det
 gi(3) = (g(2)*g(5) - g(3)*g(4)) / det
 gi(4) = (g(1)*g(6) - g(3)*g(3)) / det
 gi(5) = (g(2)*g(3) - g(1)*g(5)) / det
 gi(6) = (g(1)*g(4) - g(2)*g(2)) / det

end subroutine invert_sym3_packed

!----------------------------------------------------------------
!+
!  Inverse of a symmetric 3x3 matrix stored as a full (3,3) array
!+
!----------------------------------------------------------------
pure subroutine invert_sym3_full(g, gi)
 real(dp), intent(in) :: g(3, 3)
 real(dp), intent(out) :: gi(3, 3)
 real(dp) :: gp(6), gip(6)

 gp = [g(1, 1), g(1, 2), g(1, 3), g(2, 2), g(2, 3), g(3, 3)]
 call invert_sym3_packed(gp, gip)
 gi(1, :) = gip(1:3)
 gi(2, :) = [gip(2), gip(4), gip(5)]
 gi(3, :) = [gip(3), gip(5), gip(6)]

end subroutine invert_sym3_full

!----------------------------------------------------------------
!+
!  Determinant of a 3x3 matrix
!+
!----------------------------------------------------------------
pure real(dp) function det3(g)
 real(dp), intent(in) :: g(3, 3)

 det3 = g(1,1)*(g(2,2)*g(3,3) - g(2,3)*g(3,2)) - g(1,2)*(g(2,1)*g(3,3) - g(2,3)*g(3,1)) &
      + g(1,3)*(g(2,1)*g(3,2) - g(2,2)*g(3,1))

end function det3

end module matrix_utils
