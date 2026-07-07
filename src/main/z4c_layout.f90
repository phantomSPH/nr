!--------------------------------------------------------------------------!
! NR code — Z4c evolved-variable layout and indices
!--------------------------------------------------------------------------!
module z4c_layout
!
! Chi-BSSN-like Z4c variables with auxiliary constraint fields Theta and Z^i.
! The first 21 entries match bssn_layout; Theta and Z^i carry constraint
! damping (see evolve_z4c_rhs.c).
!
! :References: Hilditch et al., Phys. Rev. D 88, 084057 (2013)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: z4c_nvar = 25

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
 integer, parameter, public :: ivar_Zx    = 23
 integer, parameter, public :: ivar_Zy    = 24
 integer, parameter, public :: ivar_Zz    = 25

 public :: z4c_pack_state
 public :: z4c_unpack_state

contains

!----------------------------------------------------------------
!+
!  Pack Z4c variables at a point (see bssn_pack_state for indexing note)
!+
!----------------------------------------------------------------
subroutine z4c_pack_state(u, nghost, i, j, k, state)
 integer, intent(in) :: nghost
 real(dp), intent(in) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: state(z4c_nvar)
 integer :: n

 do n = 1, z4c_nvar
    state(n) = u(i, j, k, n)
 enddo

end subroutine z4c_pack_state

!----------------------------------------------------------------
!+
!  Unpack a length-z4c_nvar array into mesh variables
!+
!----------------------------------------------------------------
subroutine z4c_unpack_state(state, nghost, u, i, j, k)
 real(dp), intent(in) :: state(z4c_nvar)
 integer, intent(in) :: nghost
 real(dp), intent(inout) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 integer :: n

 do n = 1, z4c_nvar
    u(i, j, k, n) = state(n)
 enddo

end subroutine z4c_unpack_state

end module z4c_layout
