!--------------------------------------------------------------------------!
! NR code — kind parameters
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module kinds
!
! Working precision kinds for NR code.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: None
!
 implicit none
 integer, parameter :: dp = selected_real_kind(15, 307)
 integer, parameter :: sp = selected_real_kind(6, 37)

end module kinds
