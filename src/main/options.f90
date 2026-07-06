!--------------------------------------------------------------------------!
! NR code — runtime numerics options
!--------------------------------------------------------------------------!
module options
!
! Global runtime parameters for numerics (read from infile in later modules).
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, public :: fd_order = 4
 real(dp), public :: eps_diss = 0.15_dp

end module options
