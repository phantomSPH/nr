!--------------------------------------------------------------------------!
! NR code — matter sources for the metric evolution
!--------------------------------------------------------------------------!
module matter_source
!
! Holds the covariant stress-energy tensor T_munu on the mesh interior
! (e.g. deposited from SPH particles by Phantom) and converts it to the
! 3+1 matter sources used by the evolution equations:
!
!   rho  = n^a n^b T_ab,   S_i = -n^a T_ai,   S_ij = T_ij
!
! with n^a = (1/alpha, -beta^i/alpha) the unit normal to the slice.
!
! :References: Alcubierre (2008), Introduction to 3+1 Numerical Relativity, ch. 2
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 ! T_munu(0:3,0:3,i,j,k) on the mesh interior (no ghost cells)
 real(dp), allocatable, public :: tmunu_grid(:,:,:,:,:)

 ! T_munu on the grid computed by a host code for a given 4-metric gcov
 ! (with spatial derivatives metricderivs) on the grid at time t
 abstract interface
  subroutine tmunu_func(t, gcov, metricderivs, tmunu)
   import dp
   real(dp), intent(in) :: t, gcov(0:, 0:, :, :, :), metricderivs(0:, 0:, :, :, :, :)
   real(dp), intent(out) :: tmunu(0:, 0:, :, :, :)
  end subroutine tmunu_func
 end interface

 public :: tmunu_func

 public :: set_tmunu_source
 public :: clear_tmunu_source
 public :: have_tmunu_source
 public :: matter_from_tmunu
 public :: point_matter

 private

contains

!----------------------------------------------------------------
!+
!  Store the covariant stress-energy tensor on the mesh interior
!+
!----------------------------------------------------------------
subroutine set_tmunu_source(tmunu)
 real(dp), intent(in) :: tmunu(0:, 0:, :, :, :)

 if (allocated(tmunu_grid)) then
    if (any(shape(tmunu_grid) /= shape(tmunu))) deallocate(tmunu_grid)
 endif
 if (.not. allocated(tmunu_grid)) &
    allocate(tmunu_grid(0:3, 0:3, size(tmunu, 3), size(tmunu, 4), size(tmunu, 5)))
 tmunu_grid = tmunu

end subroutine set_tmunu_source

!----------------------------------------------------------------
!+
!  Remove the matter source (vacuum evolution)
!+
!----------------------------------------------------------------
subroutine clear_tmunu_source()

 if (allocated(tmunu_grid)) deallocate(tmunu_grid)

end subroutine clear_tmunu_source

!----------------------------------------------------------------
!+
!  Whether a matter source has been set
!+
!----------------------------------------------------------------
logical function have_tmunu_source()

 have_tmunu_source = allocated(tmunu_grid)

end function have_tmunu_source

!----------------------------------------------------------------
!+
!  3+1 matter sources at a point from T_munu, the lapse and the shift,
!  packed as matter(10) = rho, S_x, S_y, S_z, S_xx, S_xy, S_xz, S_yy, S_yz, S_zz
!+
!----------------------------------------------------------------
pure subroutine matter_from_tmunu(tmunu, alpha, beta, matter)
 real(dp), intent(in) :: tmunu(0:3, 0:3), alpha, beta(3)
 real(dp), intent(out) :: matter(10)
 real(dp) :: n(0:3)
 integer :: a, b, i

 n(0) = 1._dp / alpha
 n(1:3) = -beta / alpha
 matter(1) = 0._dp
 do b = 0, 3
    do a = 0, 3
       matter(1) = matter(1) + n(a) * n(b) * tmunu(a, b)
    enddo
 enddo
 do i = 1, 3
    matter(1 + i) = -dot_product(n, tmunu(:, i))
 enddo
 matter(5) = tmunu(1, 1)
 matter(6) = tmunu(1, 2)
 matter(7) = tmunu(1, 3)
 matter(8) = tmunu(2, 2)
 matter(9) = tmunu(2, 3)
 matter(10) = tmunu(3, 3)

end subroutine matter_from_tmunu

!----------------------------------------------------------------
!+
!  3+1 matter sources at interior cell (i,j,k), zero if no source is set
!+
!----------------------------------------------------------------
subroutine point_matter(i, j, k, alpha, beta, matter)
 integer, intent(in) :: i, j, k
 real(dp), intent(in) :: alpha, beta(3)
 real(dp), intent(out) :: matter(10)

 if (allocated(tmunu_grid)) then
    call matter_from_tmunu(tmunu_grid(:, :, i, j, k), alpha, beta, matter)
 else
    matter = 0._dp
 endif

end subroutine point_matter

end module matter_source
