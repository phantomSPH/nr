!--------------------------------------------------------------------------!
! NR code — runtime numerics and evolution options
!--------------------------------------------------------------------------!
module options
!
! Global runtime parameters (read from infile via infile_utils).
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, evolve_formulation, kappa1, kappa2,
!                       bssn_eta, lapse_gauge, prescribed_lapse
!
! :Dependencies: kinds, infile_utils
!
 use kinds, only: dp
 use infile_utils, only: inopts, write_inopt, read_inopt
 implicit none

 integer, public :: fd_order = 4
 integer, public :: rk_order = 4
 real(dp), public :: eps_diss = 0.15_dp
 real(dp), public :: courant = 0.5_dp
 real(dp), public :: wave_speed = 1._dp

 character(len=32), public :: evolve_formulation = 'dummy'
 real(dp), public :: kappa1 = 0.02_dp
 real(dp), public :: kappa2 = 0._dp
 real(dp), public :: bssn_eta = 1._dp
 character(len=32), public :: lapse_gauge = '1pluslog'
 character(len=32), public :: prescribed_lapse = 'none'

 integer, parameter, public :: lapse_id_1pluslog = 0
 integer, parameter, public :: lapse_id_frozen = 1
 integer, parameter, public :: lapse_id_prescribed = 2

 public :: write_options_evolve
 public :: read_options_evolve
 public :: lapse_gauge_id

contains

!----------------------------------------------------------------
!+
!  Write evolution and numerics options to an open infile unit
!+
!----------------------------------------------------------------
subroutine write_options_evolve(iunit)
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# NR evolution and numerics options'
 call write_inopt(trim(evolve_formulation), 'formulation', &
      'evolution scheme (dummy|bssn|z4c|ccz4|ghg)', iunit)
 call write_inopt(fd_order, 'fd_order', 'finite-difference stencil order (2 or 4)', iunit)
 call write_inopt(eps_diss, 'eps_diss', 'Kreiss-Oliger dissipation strength', iunit)
 call write_inopt(kappa1, 'kappa1', 'Z4c/CCZ4 constraint damping kappa1', iunit)
 call write_inopt(kappa2, 'kappa2', 'Z4c/CCZ4 constraint damping kappa2', iunit)
 call write_inopt(bssn_eta, 'bssn_eta', 'BSSN Gamma-driver shift damping eta (0=frozen shift)', iunit)
 call write_inopt(lapse_gauge, 'lapse_gauge', &
      'lapse driver: 1pluslog | frozen | prescribed', iunit)
 call write_inopt(prescribed_lapse, 'prescribed_lapse', &
      'prescribed lapse source when lapse_gauge=prescribed (none|gowdy)', iunit)

end subroutine write_options_evolve

!----------------------------------------------------------------
!+
!  Read evolution and numerics options from an infile database
!+
!----------------------------------------------------------------
subroutine read_options_evolve(db, nerr)
 type(inopts), intent(inout) :: db(:)
 integer, intent(inout) :: nerr

 call read_inopt(evolve_formulation, 'formulation', db, errcount=nerr)
 call read_inopt(fd_order, 'fd_order', db, errcount=nerr)
 call read_inopt(eps_diss, 'eps_diss', db, errcount=nerr)
 call read_inopt(kappa1, 'kappa1', db, errcount=nerr)
 call read_inopt(kappa2, 'kappa2', db, errcount=nerr)
 call read_inopt(bssn_eta, 'bssn_eta', db, errcount=nerr)
 call read_inopt(lapse_gauge, 'lapse_gauge', db, errcount=nerr)
 call read_inopt(prescribed_lapse, 'prescribed_lapse', db, errcount=nerr)

end subroutine read_options_evolve

!----------------------------------------------------------------
!+
!  Integer lapse-gauge code for the BSSN-like C RHS kernels
!+
!----------------------------------------------------------------
integer function lapse_gauge_id()
 character(len=32) :: key

 key = trim(adjustl(lapse_gauge))
 select case (key)
 case ('1pluslog', '1+log', 'onepluslog')
    lapse_gauge_id = lapse_id_1pluslog
 case ('frozen', 'harmonic')
    lapse_gauge_id = lapse_id_frozen
 case ('prescribed')
    lapse_gauge_id = lapse_id_prescribed
 case default
    lapse_gauge_id = lapse_id_1pluslog
 end select

end function lapse_gauge_id

end module options
