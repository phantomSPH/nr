!--------------------------------------------------------------------------!
! NR code — minimal configuration for linking Phantom io/testutils
!--------------------------------------------------------------------------!
module dim
!
! Minimal dim module for serial NR builds using Phantom utilities.
! Phantom io.F90 only requires the mpi flag from this module.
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
 logical, parameter :: mpi = .false.

end module dim
