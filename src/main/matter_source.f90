!--------------------------------------------------------------------------!
! NR code — matter sources for the metric evolution
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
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

 ! the same for a mesh block evaluated by one thread while other threads
 ! evaluate other blocks (see set_block_source): private to each thread
 real(dp), allocatable :: tmunu_block(:,:,:,:,:)
 logical :: block_source = .false.
 !$omp threadprivate(tmunu_block, block_source)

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
 public :: dust_tmunu
 public :: set_block_source

 private

contains

!----------------------------------------------------------------
!+
!  Store the covariant stress-energy tensor on the mesh interior
!+
!----------------------------------------------------------------
subroutine set_tmunu_source(tmunu)
 real(dp), intent(in) :: tmunu(0:, 0:, :, :, :)

 if (block_source) then
    if (allocated(tmunu_block)) deallocate(tmunu_block)
    allocate(tmunu_block, source=tmunu)
    return
 endif
 if (allocated(tmunu_grid)) then
    if (any(shape(tmunu_grid) /= shape(tmunu))) deallocate(tmunu_grid)
 endif
 if (.not. allocated(tmunu_grid)) &
    allocate(tmunu_grid(0:3, 0:3, size(tmunu, 3), size(tmunu, 4), size(tmunu, 5)))
 tmunu_grid = tmunu

end subroutine set_tmunu_source

!----------------------------------------------------------------
!+
!  Switch the calling thread to (on = .true.) or from its own matter
!  source: while on, set_tmunu_source and point_matter use a copy private
!  to the thread, so that threads can evaluate the right-hand sides of
!  different mesh blocks at the same time (any parallel loops inside are
!  then nested, and run on the calling thread alone)
!+
!----------------------------------------------------------------
subroutine set_block_source(on)
 logical, intent(in) :: on

 block_source = on
 if (.not. on .and. allocated(tmunu_block)) deallocate(tmunu_block)

end subroutine set_block_source

!----------------------------------------------------------------
!+
!  Covariant T_munu of dust (pressureless matter) on the grid, from its
!  coordinate densities dens = sqrt(gamma) rho W (the conserved density)
!  and mom_i = dens u_i, which do not depend on the metric, in the
!  4-metric gcov at each node:
!
!     T_munu = dens u_mu u_nu/(sqrt(gamma) W),  W = sqrt(1 + gamma^ij u_i u_j),
!     u_0 = beta^i u_i - alpha W
!+
!----------------------------------------------------------------
subroutine dust_tmunu(gcov, dens, mom, tmunu)
 use matrix_utils, only: invert_sym3, det3
 real(dp), intent(in) :: gcov(0:, 0:, :, :, :), dens(:,:,:), mom(:,:,:,:)
 real(dp), intent(out) :: tmunu(0:, 0:, :, :, :)
 real(dp) :: g3(3, 3), gi(3, 3), betad(3), betau(3), ui(4), alpha, wlor, sqrtgam
 integer :: i, j, k, mu

 !$omp parallel do default(shared) collapse(2) &
 !$omp private(i, j, k, mu, g3, gi, betad, betau, ui, alpha, wlor, sqrtgam)
 do k = 1, size(dens, 3)
    do j = 1, size(dens, 2)
       do i = 1, size(dens, 1)
          if (dens(i, j, k) <= 0._dp) then
             tmunu(:, :, i, j, k) = 0._dp
             cycle
          endif
          g3 = gcov(1:3, 1:3, i, j, k)
          call invert_sym3(g3, gi)
          betad = gcov(0, 1:3, i, j, k)
          betau = matmul(gi, betad)
          alpha = sqrt(dot_product(betad, betau) - gcov(0, 0, i, j, k))
          sqrtgam = sqrt(det3(g3))
          ! spatial u_i, Lorentz factor and u_0
          ui(2:4) = mom(:, i, j, k) / dens(i, j, k)
          wlor = sqrt(1._dp + dot_product(ui(2:4), matmul(gi, ui(2:4))))
          ui(1) = dot_product(betau, ui(2:4)) - alpha * wlor
          do mu = 0, 3
             tmunu(mu, :, i, j, k) = dens(i, j, k) * ui(mu+1) * ui / (sqrtgam * wlor)
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine dust_tmunu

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

 if (block_source) then
    if (allocated(tmunu_block)) then
       call matter_from_tmunu(tmunu_block(:, :, i, j, k), alpha, beta, matter)
    else
       matter = 0._dp
    endif
 elseif (allocated(tmunu_grid)) then
    call matter_from_tmunu(tmunu_grid(:, :, i, j, k), alpha, beta, matter)
 else
    matter = 0._dp
 endif

end subroutine point_matter

end module matter_source
