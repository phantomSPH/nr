!--------------------------------------------------------------------------!
! NR code — evolved-variable layout of the conformal formulations
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module conformal_layout
!
! Variables of the conformal (BSSN-family) formulations, stored per mesh
! cell in u(:,:,:,ivar). All three share the first 21 variables; Z4c and
! CCZ4 add Theta:
!
!   chi, gt_ij (conformal metric), K (BSSN, CCZ4) or Khat = K - 2 Theta (Z4c),
!   At_ij, Gt^i (BSSN, Z4c) or Ghat^i (CCZ4), alpha, beta^i, [Theta]
!
! :References: Alic et al. (2012) PRD 85, 064040; Hilditch et al. (2013) PRD 88, 084057
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: None
!
 implicit none

 !--- formulations
 integer, parameter, public :: iconf_bssn = 1
 integer, parameter, public :: iconf_z4c  = 2
 integer, parameter, public :: iconf_ccz4 = 3

 !--- variable indices
 integer, parameter, public :: ivar_chi   = 1
 integer, parameter, public :: ivar_gxx   = 2
 integer, parameter, public :: ivar_gxy   = 3
 integer, parameter, public :: ivar_gxz   = 4
 integer, parameter, public :: ivar_gyy   = 5
 integer, parameter, public :: ivar_gyz   = 6
 integer, parameter, public :: ivar_gzz   = 7
 integer, parameter, public :: ivar_K     = 8
 integer, parameter, public :: ivar_Axx   = 9
 integer, parameter, public :: ivar_Axy   = 10
 integer, parameter, public :: ivar_Axz   = 11
 integer, parameter, public :: ivar_Ayy   = 12
 integer, parameter, public :: ivar_Ayz   = 13
 integer, parameter, public :: ivar_Azz   = 14
 integer, parameter, public :: ivar_Gamx  = 15
 integer, parameter, public :: ivar_Gamy  = 16
 integer, parameter, public :: ivar_Gamz  = 17
 integer, parameter, public :: ivar_alpha = 18
 integer, parameter, public :: ivar_betax = 19
 integer, parameter, public :: ivar_betay = 20
 integer, parameter, public :: ivar_betaz = 21
 integer, parameter, public :: ivar_theta = 22

 !--- largest number of variables and of constraint outputs (H, M^i, Theta, Z^i)
 integer, parameter, public :: conformal_maxvar = 22
 integer, parameter, public :: conformal_maxcon = 8

 !--- names of the variables (tilde quantities: gt, At, Gt)
 character(len=*), parameter, public :: conformal_labels(conformal_maxvar) = &
      [character(len=5) :: 'chi', 'gtxx', 'gtxy', 'gtxz', 'gtyy', 'gtyz', 'gtzz', 'K', &
       'Atxx', 'Atxy', 'Atxz', 'Atyy', 'Atyz', 'Atzz', 'Gtx', 'Gty', 'Gtz', &
       'alpha', 'betax', 'betay', 'betaz', 'theta']

 public :: conformal_nvars
 public :: conformal_ncon

 private

contains

!----------------------------------------------------------------
!+
!  Number of evolved variables of a conformal formulation
!+
!----------------------------------------------------------------
pure integer function conformal_nvars(form)
 integer, intent(in) :: form

 if (form == iconf_bssn) then
    conformal_nvars = 21
 else
    conformal_nvars = 22
 endif

end function conformal_nvars

!----------------------------------------------------------------
!+
!  Number of constraint outputs: H, M^i and, for Z4c/CCZ4, Theta and Z^i
!+
!----------------------------------------------------------------
pure integer function conformal_ncon(form)
 integer, intent(in) :: form

 if (form == iconf_bssn) then
    conformal_ncon = 4
 else
    conformal_ncon = 8
 endif

end function conformal_ncon

end module conformal_layout
