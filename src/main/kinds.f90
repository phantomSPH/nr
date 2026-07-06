!--------------------------------------------------------------------------!
! NR code — kind parameters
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
