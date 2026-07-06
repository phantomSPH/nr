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
 integer, public :: rk_order = 4
 real(dp), public :: eps_diss = 0.15_dp
 real(dp), public :: courant = 0.5_dp
 real(dp), public :: wave_speed = 1._dp

end module options
