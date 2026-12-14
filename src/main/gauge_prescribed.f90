!--------------------------------------------------------------------------!
! NR code — prescribed lapse drivers for BSSN-like evolvers
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module gauge_prescribed
!
! Fills the per-cell prescribed lapse time derivative used when
! nr_options%lapse_gauge = 'prescribed'.
!
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004)
!
! :Owner: NR developers
!
! :Runtime parameters: prescribed_lapse (from options)
!
! :Dependencies: kinds, mesh_base, nr_options, awa_analytic
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use nr_options, only: prescribed_lapse
 use awa_analytic, only: awa_gowdy_dalpha_dt
 implicit none

 public :: fill_prescribed_lapse_rate

contains

!----------------------------------------------------------------
!+
!  Fill d alpha / d t|_prescribed on the mesh interior
!+
!----------------------------------------------------------------
subroutine fill_prescribed_lapse_rate(mesh, t, rate)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: t
 real(dp), intent(out) :: rate(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:)
 real(dp) :: x, y, z
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax
 character(len=32) :: key

 rate = 0._dp
 key = trim(adjustl(prescribed_lapse))
 if (key == 'none') return

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 select case (key)
 case ('gowdy')
    do k = kmin, kmax
       do j = jmin, jmax
          do i = imin, imax
             call mesh%coord(i, j, k, x, y, z)
             rate(i, j, k) = awa_gowdy_dalpha_dt(t, z)
          enddo
       enddo
    enddo
 case default
    write(*,'(a,a,a)') ' WARNING: unknown prescribed_lapse "', trim(key), '" — using zero'
 end select

end subroutine fill_prescribed_lapse_rate

end module gauge_prescribed
