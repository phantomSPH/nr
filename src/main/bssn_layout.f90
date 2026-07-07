!--------------------------------------------------------------------------!
! NR code — BSSN evolved-variable layout and indices
!--------------------------------------------------------------------------!
module bssn_layout
!
! Chi-formulation BSSN variables stored per mesh cell in u(:,:,:,ivar).
! Spatial metric components are the conformal metric gammatilde_ij.
!
! :References: Shibata, Numerical Relativity (chi formulation)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: bssn_nvar = 21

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

 public :: bssn_pack_state
 public :: bssn_unpack_state

contains

!----------------------------------------------------------------
!+
!  Pack BSSN variables at a point into a length-bssn_nvar array.
!
!  u must be indexed from 1-nghost (ghost-extended mesh storage): an
!  assumed-shape dummy without an explicit lower bound would silently
!  remap the caller's index origin to 1, shifting every lookup by nghost
!  cells (invisible for spatially-uniform data, but wrong for anything
!  that actually varies in space).
!+
!----------------------------------------------------------------
subroutine bssn_pack_state(u, nghost, i, j, k, state)
 integer, intent(in) :: nghost
 real(dp), intent(in) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 real(dp), intent(out) :: state(bssn_nvar)
 integer :: n

 do n = 1, bssn_nvar
    state(n) = u(i, j, k, n)
 enddo

end subroutine bssn_pack_state

!----------------------------------------------------------------
!+
!  Unpack a length-bssn_nvar array into BSSN mesh variables (see note on
!  ghost-extended indexing above)
!+
!----------------------------------------------------------------
subroutine bssn_unpack_state(state, nghost, u, i, j, k)
 real(dp), intent(in) :: state(bssn_nvar)
 integer, intent(in) :: nghost
 real(dp), intent(inout) :: u(1-nghost:, 1-nghost:, 1-nghost:, :)
 integer, intent(in) :: i, j, k
 integer :: n

 do n = 1, bssn_nvar
    u(i, j, k, n) = state(n)
 enddo

end subroutine bssn_unpack_state

end module bssn_layout
