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
! :Runtime parameters: fd_order, eps_diss, evolve_formulation, kappa1, kappa2, bssn_eta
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

 public :: write_options_evolve
 public :: read_options_evolve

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
 call write_inopt(bssn_eta, 'bssn_eta', 'BSSN Gamma-driver shift damping eta', iunit)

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

end subroutine read_options_evolve

end module options
