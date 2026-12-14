!--------------------------------------------------------------------------!
! NR code — minimal configuration for linking Phantom io/testutils
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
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
