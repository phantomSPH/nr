!--------------------------------------------------------------------------!
! NR code — runtime numerics and evolution options
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module nr_options
!
! Global runtime parameters (read from infile via infile_utils).
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: fd_order, eps_diss, evolve_formulation, kappa1, kappa2, kappa3,
!                       bssn_eta, lapse_gauge, prescribed_lapse, harmonic_f,
!                       shift_gauge, shift_coeff, upwind_advection, chi_floor,
!                       enforce_algebraic, outer_bc,
!                       amr_maxlevel, amr_blocksize, amr_curv_tol, punc_radius,
!                       wave_radius, wave_level, punc_id_nh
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
 real(dp), public :: courant_expansion = 0._dp
 real(dp), public :: wave_speed = 1._dp

 character(len=32), public :: evolve_formulation = 'dummy'
 real(dp), public :: kappa1 = 0.02_dp
 real(dp), public :: kappa2 = 0._dp
 real(dp), public :: kappa3 = 1._dp
 real(dp), public :: bssn_eta = 1._dp
 character(len=32), public :: lapse_gauge = '1pluslog'
 character(len=32), public :: prescribed_lapse = 'none'
 real(dp), public :: harmonic_f = 1._dp

 ! shift condition: 'integrated' d_t beta^i = eta (Gt^i - beta^i), or the
 ! moving-puncture Gamma-driver d_t beta^i = beta^j d_j beta^i
 ! + shift_coeff Gt^i - eta beta^i ('puncture')
 character(len=32), public :: shift_gauge = 'integrated'
 real(dp), public :: shift_coeff = 0.75_dp
 ! one-sided (upwinded) stencils for the advection terms beta^k d_k u
 logical, public :: upwind_advection = .false.
 ! lower bound on chi in the RHS, which near a puncture tends to zero (0=off)
 real(dp), public :: chi_floor = 0._dp
 ! reset det(gt_ij) = 1 and gt^ij At_ij = 0 after every Runge-Kutta stage
 ! (conformal formulations on the refined hierarchy)
 logical, public :: enforce_algebraic = .false.
 ! outer boundary of the root grid: 'periodic' or 'radiative' (isolated systems)
 character(len=32), public :: outer_bc = 'periodic'

 ! adaptive mesh refinement: deepest level (0 = uniform grid), nodes per
 ! block and dimension, and threshold of the relative curvature criterion
 ! dx^2 |d_i d_j f|/|f| of chi and alpha (0 = off)
 integer, public :: amr_maxlevel = 0
 integer, public :: amr_blocksize = 16
 real(dp), public :: amr_curv_tol = 0._dp
 ! refinement about moving punctures: radius of the finest level about each
 ! one (doubling with each coarser level), and optionally a sphere about
 ! the origin refined down to wave_level to resolve the gravitational waves
 real(dp), public :: punc_radius = 1.5_dp
 real(dp), public :: wave_radius = 0._dp
 integer, public :: wave_level = 0
 ! puncture initial data: nodes per half-width of each box of the nested
 ! elliptic solver (spacing of the finest box = its half-width / punc_id_nh)
 integer, public :: punc_id_nh = 32

 integer, parameter, public :: lapse_id_1pluslog = 0
 integer, parameter, public :: lapse_id_frozen = 1
 integer, parameter, public :: lapse_id_prescribed = 2
 integer, parameter, public :: lapse_id_harmonic = 3

 integer, parameter, public :: shift_id_integrated = 0
 integer, parameter, public :: shift_id_puncture = 1

 public :: write_options_evolve
 public :: read_options_evolve
 public :: lapse_gauge_id
 public :: shift_gauge_id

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
 call write_inopt(fd_order, 'fd_order', 'finite-difference stencil order (2, 4 or 6)', iunit)
 call write_inopt(courant, 'courant', 'Courant number of the NR timestep', iunit)
 call write_inopt(courant_expansion, 'courant_expansion', &
      'also limit the NR timestep to |alpha K| dt < courant_expansion (0=off)', iunit)
 call write_inopt(eps_diss, 'eps_diss', 'Kreiss-Oliger dissipation strength (dimensionless, matched to fd_order)', iunit)
 call write_inopt(kappa1, 'kappa1', 'Z4c/CCZ4/GHG constraint damping kappa1', iunit)
 call write_inopt(kappa2, 'kappa2', 'Z4c/CCZ4 constraint damping kappa2', iunit)
 call write_inopt(kappa3, 'kappa3', 'CCZ4 shift-term coefficient kappa3 (1 = covariant)', iunit)
 call write_inopt(bssn_eta, 'bssn_eta', 'BSSN Gamma-driver shift damping eta (0=frozen shift)', iunit)
 call write_inopt(lapse_gauge, 'lapse_gauge', &
      'lapse driver: 1pluslog | harmonic | frozen | prescribed', iunit)
 call write_inopt(harmonic_f, 'harmonic_f', &
      'f in d_t alpha = -f alpha^2 K for lapse_gauge=harmonic (1=harmonic)', iunit)
 call write_inopt(prescribed_lapse, 'prescribed_lapse', &
      'prescribed lapse source when lapse_gauge=prescribed (none|gowdy)', iunit)
 call write_inopt(shift_gauge, 'shift_gauge', 'shift driver: integrated | puncture', iunit)
 call write_inopt(shift_coeff, 'shift_coeff', &
      'coefficient of Gt^i in the puncture Gamma-driver (3/4 typical)', iunit)
 call write_inopt(upwind_advection, 'upwind_advection', 'one-sided stencils for advection terms', iunit)
 call write_inopt(chi_floor, 'chi_floor', 'lower bound on chi in the RHS near punctures (0=off)', iunit)
 call write_inopt(enforce_algebraic, 'enforce_algebraic', &
      'reset det(gt) = 1 and tr(At) = 0 after each Runge-Kutta stage', iunit)
 call write_inopt(outer_bc, 'outer_bc', 'outer boundary of the NR grid: periodic | radiative', iunit)
 call write_inopt(amr_maxlevel, 'amr_maxlevel', 'deepest level of mesh refinement (0=uniform grid)', iunit)
 call write_inopt(amr_blocksize, 'amr_blocksize', 'nodes per refined block and dimension (even, >= 8)', iunit)
 call write_inopt(amr_curv_tol, 'amr_curv_tol', &
      'refine where dx^2 |d_i d_j f|/|f| of chi or alpha exceeds this (0=off)', iunit)
 call write_inopt(punc_radius, 'punc_radius', &
      'radius of the finest level about each puncture (doubles per coarser level)', iunit)
 call write_inopt(wave_radius, 'wave_radius', 'radius of the refined wave zone about the origin (0=off)', iunit)
 call write_inopt(wave_level, 'wave_level', 'level of refinement of the wave zone', iunit)
 call write_inopt(punc_id_nh, 'punc_id_nh', 'nodes per half-width of the puncture initial-data boxes', iunit)

end subroutine write_options_evolve

!----------------------------------------------------------------
!+
!  Read evolution and numerics options from an infile database
!+
!----------------------------------------------------------------
subroutine read_options_evolve(db, nerr)
 type(inopts), intent(inout) :: db(:)
 integer, intent(inout) :: nerr
 integer :: ierr

 call read_inopt(evolve_formulation, 'formulation', db, errcount=nerr)
 call read_inopt(fd_order, 'fd_order', db, errcount=nerr)
 call read_inopt(courant, 'courant', db, errcount=nerr)
 call read_inopt(courant_expansion, 'courant_expansion', db, errcount=nerr)
 call read_inopt(eps_diss, 'eps_diss', db, errcount=nerr)
 call read_inopt(kappa1, 'kappa1', db, errcount=nerr)
 call read_inopt(kappa2, 'kappa2', db, errcount=nerr)
 call read_inopt(kappa3, 'kappa3', db, errcount=nerr)
 call read_inopt(bssn_eta, 'bssn_eta', db, errcount=nerr)
 call read_inopt(lapse_gauge, 'lapse_gauge', db, errcount=nerr)
 call read_inopt(harmonic_f, 'harmonic_f', db, errcount=nerr)
 call read_inopt(prescribed_lapse, 'prescribed_lapse', db, errcount=nerr)
 call read_inopt(shift_gauge, 'shift_gauge', db, default='integrated', errcount=nerr)
 call read_inopt(shift_coeff, 'shift_coeff', db, default=0.75_dp, errcount=nerr)
 call read_inopt(upwind_advection, 'upwind_advection', db, default=.false., errcount=nerr)
 call read_inopt(chi_floor, 'chi_floor', db, min=0._dp, default=0._dp, errcount=nerr)
 ! keeps the value preset by the calling program if absent from the infile
 ! (ierr < 0); a value that cannot be read counts as an error
 call read_inopt(enforce_algebraic, 'enforce_algebraic', db, err=ierr)
 if (ierr > 0) nerr = nerr + 1
 call read_inopt(outer_bc, 'outer_bc', db, default='periodic', errcount=nerr)
 call read_inopt(amr_maxlevel, 'amr_maxlevel', db, min=0, max=20, default=0, errcount=nerr)
 call read_inopt(amr_blocksize, 'amr_blocksize', db, min=8, default=16, errcount=nerr)
 call read_inopt(amr_curv_tol, 'amr_curv_tol', db, min=0._dp, default=0._dp, errcount=nerr)
 call read_inopt(punc_radius, 'punc_radius', db, min=0._dp, default=1.5_dp, errcount=nerr)
 call read_inopt(wave_radius, 'wave_radius', db, min=0._dp, default=0._dp, errcount=nerr)
 call read_inopt(wave_level, 'wave_level', db, min=0, default=0, errcount=nerr)
 call read_inopt(punc_id_nh, 'punc_id_nh', db, min=8, default=32, errcount=nerr)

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
 case ('harmonic')
    lapse_gauge_id = lapse_id_harmonic
 case ('frozen')
    lapse_gauge_id = lapse_id_frozen
 case ('prescribed')
    lapse_gauge_id = lapse_id_prescribed
 case default
    write(*,'(a,a,a)') ' ERROR: unknown lapse_gauge "', trim(key), '"'
    stop 1
 end select

end function lapse_gauge_id

!----------------------------------------------------------------
!+
!  Integer shift-gauge code (shift_id_integrated or shift_id_puncture)
!+
!----------------------------------------------------------------
integer function shift_gauge_id()
 character(len=32) :: key

 key = trim(adjustl(shift_gauge))
 select case (key)
 case ('integrated')
    shift_gauge_id = shift_id_integrated
 case ('puncture', 'gammadriver')
    shift_gauge_id = shift_id_puncture
 case default
    write(*,'(a,a,a)') ' ERROR: unknown shift_gauge "', trim(key), '"'
    stop 1
 end select

end function shift_gauge_id

end module nr_options