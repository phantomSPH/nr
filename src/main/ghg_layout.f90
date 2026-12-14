!--------------------------------------------------------------------------!
! NR code — GHG evolved-variable layout and indices
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module ghg_layout
!
! 3+1 generalized harmonic gauge (Brown 2011): spatial metric g_ij,
! extrinsic curvature K_ij, lapse alpha, shift beta^i, and auxiliary
! fields pi (conjugate to alpha) and rho^i (conjugate to beta^i).
!
! :References: Brown, Phys. Rev. D 84, 124012 (2011)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: None
!
 implicit none

 integer, parameter, public :: ghg_nvar = 20

 integer, parameter, public :: ivar_gxx   = 1
 integer, parameter, public :: ivar_gxy   = 2
 integer, parameter, public :: ivar_gxz   = 3
 integer, parameter, public :: ivar_gyy   = 4
 integer, parameter, public :: ivar_gyz   = 5
 integer, parameter, public :: ivar_gzz   = 6
 integer, parameter, public :: ivar_Kxx   = 7
 integer, parameter, public :: ivar_Kxy   = 8
 integer, parameter, public :: ivar_Kxz   = 9
 integer, parameter, public :: ivar_Kyy   = 10
 integer, parameter, public :: ivar_Kyz   = 11
 integer, parameter, public :: ivar_Kzz   = 12
 integer, parameter, public :: ivar_alpha = 13
 integer, parameter, public :: ivar_betax = 14
 integer, parameter, public :: ivar_betay = 15
 integer, parameter, public :: ivar_betaz = 16
 integer, parameter, public :: ivar_pi    = 17
 integer, parameter, public :: ivar_rhox  = 18
 integer, parameter, public :: ivar_rhoy  = 19
 integer, parameter, public :: ivar_rhoz  = 20

 !--- names of the variables
 character(len=*), parameter, public :: ghg_labels(ghg_nvar) = &
      [character(len=5) :: 'gxx', 'gxy', 'gxz', 'gyy', 'gyz', 'gzz', 'Kxx', 'Kxy', 'Kxz', &
       'Kyy', 'Kyz', 'Kzz', 'alpha', 'betax', 'betay', 'betaz', 'pi', 'rhox', 'rhoy', 'rhoz']

end module ghg_layout
