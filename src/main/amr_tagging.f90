!--------------------------------------------------------------------------!
! NR code — refinement criteria for the adaptive mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module amr_tagging
!
! Refinement flags for amr_regrid (the tagger amr_tag_default). A block
! region at level l is refined if
!
!  - it intersects one of the refinement spheres (centre, radius, level)
!    with l < level: e.g. spheres following the punctures of a black-hole
!    binary, moved by the host between regrids; or
!  - the metric is curved on the scale of the grid: the largest relative
!    undivided second difference dx_l^2 |d_i d_j f|/|f| (Frobenius norm over
!    i,j) of the chosen positive fields f (e.g. chi and alpha) exceeds
!    tag_curv_tol. Being relative, it refines towards a puncture, where
!    chi ~ r^4 gives dx^2 |d_i d_j chi|/chi ~ 12 dx^2/r^2.
!
! Particles (or other points) needing a given level are flagged directly
! through the point arguments of amr_regrid.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, amr_hierarchy
!
 use kinds, only: dp
 use amr_hierarchy, only: amr_grid, amr_dx
 implicit none

 integer, parameter, public :: max_spheres = 8, max_tag_vars = 8

 ! threshold of the relative second differences (0 = no curvature criterion)
 real(dp), public :: tag_curv_tol = 0._dp
 ! fields whose second differences are measured
 integer, public :: ntag_vars = 0
 integer, public :: tag_vars(max_tag_vars) = 0
 ! refinement spheres
 integer, public :: nspheres = 0
 real(dp), public :: sphere_x(3, max_spheres) = 0._dp, sphere_r(max_spheres) = 0._dp
 integer, public :: sphere_level(max_spheres) = 0
 ! factor by which the radius of a sphere grows per level below its finest
 ! (2 gives nested boxes of constant resolution in nodes per radius)
 real(dp), public :: sphere_grow(max_spheres) = 1._dp

 public :: amr_tag_default, amr_set_sphere, amr_clear_tags, curvature_estimate

 private

contains

!----------------------------------------------------------------
!+
!  Remove all refinement criteria
!+
!----------------------------------------------------------------
subroutine amr_clear_tags()

 tag_curv_tol = 0._dp
 ntag_vars = 0
 nspheres = 0

end subroutine amr_clear_tags

!----------------------------------------------------------------
!+
!  Set (or add, if i > nspheres) refinement sphere i: radius r at its
!  finest level, growing by the factor grow per coarser level
!+
!----------------------------------------------------------------
subroutine amr_set_sphere(i, x, r, level, grow)
 integer, intent(in) :: i, level
 real(dp), intent(in) :: x(3), r
 real(dp), intent(in), optional :: grow

 if (i < 1 .or. i > max_spheres) return
 sphere_x(:, i) = x
 sphere_r(i) = r
 sphere_level(i) = level
 sphere_grow(i) = 1._dp
 if (present(grow)) sphere_grow(i) = grow
 nspheres = max(nspheres, i)

end subroutine amr_set_sphere

!----------------------------------------------------------------
!+
!  Refinement flag of the block region at level l with block coordinates
!  c, held by block id from local index off+1 (see amr_tag_func)
!+
!----------------------------------------------------------------
subroutine amr_tag_default(g, l, c, id, off, refine)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: l, c(3), id, off(3)
 logical, intent(out) :: refine
 real(dp) :: dx(3), xlo(3), xhi(3), dmin(3), rl
 integer :: s

 refine = .false.
 dx = amr_dx(g, l)
 xlo = g%origin + c * g%nb * dx
 xhi = xlo + (g%nb - 1) * dx
 do s = 1, nspheres
    if (l >= sphere_level(s)) cycle
    ! distance from the centre to the box of the block's nodes
    dmin = max(xlo - sphere_x(:, s), 0._dp, sphere_x(:, s) - xhi)
    ! radius of the region to be refined to level l+1
    rl = sphere_r(s)*sphere_grow(s)**(sphere_level(s) - 1 - l)
    if (sum(dmin**2) <= rl**2) then
       refine = .true.
       return
    endif
 enddo
 if (tag_curv_tol > 0._dp .and. ntag_vars > 0) then
    refine = (curvature_estimate(g%blk(id)%u, lbound(g%blk(id)%u, 1), off, g%nb, &
              tag_vars(1:ntag_vars)) > tag_curv_tol)
 endif

end subroutine amr_tag_default

!----------------------------------------------------------------
!+
!  Largest relative undivided second-difference norm sqrt(sum_ij (D_ij f)^2)/|f|
!  of the fields vars over the nb^3 nodes from local index off+1 of the
!  field array u(lo:,lo:,lo:,:) (with at least one layer of filled ghost
!  cells)
!+
!----------------------------------------------------------------
real(dp) function curvature_estimate(u, lo, off, nb, vars) result(emax)
 integer, intent(in) :: lo
 real(dp), intent(in) :: u(lo:, lo:, lo:, :)
 integer, intent(in) :: off(3), nb, vars(:)
 real(dp) :: dxx, dyy, dzz, dxy, dxz, dyz
 integer :: i, j, k, iv, v

 emax = 0._dp
 do iv = 1, size(vars)
    v = vars(iv)
    !$omp parallel do default(shared) private(i, j, k, dxx, dyy, dzz, dxy, dxz, dyz) reduction(max:emax)
    do k = off(3) + 1, off(3) + nb
       do j = off(2) + 1, off(2) + nb
          do i = off(1) + 1, off(1) + nb
             dxx = u(i+1, j, k, v) - 2._dp*u(i, j, k, v) + u(i-1, j, k, v)
             dyy = u(i, j+1, k, v) - 2._dp*u(i, j, k, v) + u(i, j-1, k, v)
             dzz = u(i, j, k+1, v) - 2._dp*u(i, j, k, v) + u(i, j, k-1, v)
             dxy = 0.25_dp*(u(i+1, j+1, k, v) - u(i+1, j-1, k, v) - u(i-1, j+1, k, v) + u(i-1, j-1, k, v))
             dxz = 0.25_dp*(u(i+1, j, k+1, v) - u(i+1, j, k-1, v) - u(i-1, j, k+1, v) + u(i-1, j, k-1, v))
             dyz = 0.25_dp*(u(i, j+1, k+1, v) - u(i, j+1, k-1, v) - u(i, j-1, k+1, v) + u(i, j-1, k-1, v))
             emax = max(emax, sqrt(dxx**2 + dyy**2 + dzz**2 + 2._dp*(dxy**2 + dxz**2 + dyz**2)) &
                              / max(abs(u(i, j, k, v)), tiny(1._dp)))
          enddo
       enddo
    enddo
    !$omp end parallel do
 enddo

end function curvature_estimate

end module amr_tagging
