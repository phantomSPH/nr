!--------------------------------------------------------------------------!
! NR code — CCZ4 evolved-variable layout and indices
!--------------------------------------------------------------------------!
module ccz4_layout
!
! Chi-BSSN-like CCZ4 variables with auxiliary constraint fields Theta and Z^i.
! The first 21 entries match bssn_layout; Theta and Z^i carry constraint
! damping (see evolve_ccz4_rhs.c).
!
! :References: Alic et al., Phys. Rev. D 83, 124049 (2011)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: ccz4_nvar = 25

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

 public :: ccz4_pack_state
 public :: ccz4_unpack_state

contains

!----------------------------------------------------------------
!+
!  Pack CCZ4 variables at a point (see bssn_pack_state for indexing note)
!+
!----------------------------------------------------------------
subroutine ccz4_pack_state(u, nghost, i, j, k, state)
 integer, intent(in) :: nghost
 real(dp), intent(in) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: state(ccz4_nvar)
 integer :: n

 do n = 1, ccz4_nvar
    state(n) = u(i, j, k, n)
 enddo

end subroutine ccz4_pack_state

!----------------------------------------------------------------
!+
!  Unpack a length-ccz4_nvar array into mesh variables
!+
!----------------------------------------------------------------
subroutine ccz4_unpack_state(state, nghost, u, i, j, k)
 real(dp), intent(in) :: state(ccz4_nvar)
 integer, intent(in) :: nghost
 real(dp), intent(inout) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 integer :: n

 do n = 1, ccz4_nvar
    u(i, j, k, n) = state(n)
 enddo

end subroutine ccz4_unpack_state

end module ccz4_layout
