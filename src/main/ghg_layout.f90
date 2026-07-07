!--------------------------------------------------------------------------!
! NR code — GHG evolved-variable layout and indices
!--------------------------------------------------------------------------!
module ghg_layout
!
! 3+1 generalized harmonic gauge (Brown 2011): spatial metric g_ij,
! extrinsic curvature K_ij, lapse alpha, shift beta^i, and auxiliary
! fields pi (conjugate to alpha) and rho^i (conjugate to beta^i).
!
! :References: Brown, Phys. Rev. D 84, 024034 (2011)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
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

 public :: ghg_pack_state
 public :: ghg_unpack_state

contains

!----------------------------------------------------------------
!+
!  Pack GHG variables at a point
!+
!----------------------------------------------------------------
subroutine ghg_pack_state(u, nghost, i, j, k, state)
 integer, intent(in) :: nghost
 real(dp), intent(in) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: state(ghg_nvar)
 integer :: n

 do n = 1, ghg_nvar
    state(n) = u(i, j, k, n)
 enddo

end subroutine ghg_pack_state

!----------------------------------------------------------------
!+
!  Unpack a length-ghg_nvar array into mesh variables
!+
!----------------------------------------------------------------
subroutine ghg_unpack_state(state, nghost, u, i, j, k)
 real(dp), intent(in) :: state(ghg_nvar)
 integer, intent(in) :: nghost
 real(dp), intent(inout) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 integer :: n

 do n = 1, ghg_nvar
    u(i, j, k, n) = state(n)
 enddo

end subroutine ghg_unpack_state

end module ghg_layout
