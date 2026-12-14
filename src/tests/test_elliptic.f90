!--------------------------------------------------------------------------!
! NR code — tests of the multigrid elliptic solver
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_elliptic
!
! Tests of elliptic_amr:
!
!  - a Gaussian with a variable coefficient and fixed boundary values:
!    fourth-order convergence on a uniform mesh and with a refined
!    sphere, and the residual falls by a fixed factor per cycle;
!  - a periodic problem without the coefficient;
!  - a Plummer potential with the fall-off boundary condition, with two
!    levels of refinement;
!  - the conformal factor of a single Bowen-York puncture, by Newton
!    iterations: mass at the puncture and conformal factor away from
!    it against the nested-box solver of puncture_data.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, amr_hierarchy, amr_tagging, elliptic_amr, puncture_data, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic, bc_outgoing
 use amr_hierarchy, only: amr_grid, amr_init, amr_destroy, amr_regrid, amr_covered, amr_maxlev
 use amr_tagging, only: amr_tag_default, amr_set_sphere, amr_clear_tags
 use elliptic_amr, only: elliptic_t, elliptic_solve, ell_u, ell_rhs, ell_coef, ell_nvar, &
      ell_periodic, ell_falloff, ell_fixed
 use puncture_data, only: puncture_solve, puncture_bare_mass, puncture_adm_at
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_elliptic_all

 private

 real(dp), parameter :: pi = 3.141592653589793_dp
 ! the analytic problems
 integer, parameter :: igauss = 1, iperiodic = 2, iplummer = 3
 ! width of the Gaussian and core radius of the Plummer potential
 real(dp), parameter :: wgauss = 0.7_dp, aplummer = 1._dp
 ! variable of the hierarchy that holds the conformal factor of the puncture
 integer, parameter :: ipsi = ell_nvar + 1

contains

!-----------------------------------------------------------------------
!+
!  Run the tests of the elliptic solver
!+
!-----------------------------------------------------------------------
subroutine test_elliptic_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> TESTING ELLIPTIC SOLVER'
 call test_fixed(ntests, npass)
 call test_periodic(ntests, npass)
 call test_falloff(ntests, npass)
 call test_puncture(ntests, npass)

end subroutine test_elliptic_all

!-----------------------------------------------------------------------
!+
!  Solution u, coefficient c and source f = Laplacian(u) - c u of
!  analytic problem icase at the point x
!+
!-----------------------------------------------------------------------
pure subroutine analytic(icase, x, u, c, f)
 integer, intent(in) :: icase
 real(dp), intent(in) :: x(3)
 real(dp), intent(out) :: u, c, f
 real(dp) :: r2

 r2 = dot_product(x, x)
 select case(icase)
 case(igauss)
    u = exp(-r2/wgauss**2)
    c = 1._dp + x(1)**2
    f = (4._dp*r2/wgauss**4 - 6._dp/wgauss**2 - c)*u
 case(iperiodic)
    u = sin(2._dp*pi*x(1))*sin(2._dp*pi*x(2))*cos(4._dp*pi*x(3))
    c = 0._dp
    f = -24._dp*pi**2*u
 case default
    u = 1._dp/sqrt(r2 + aplummer**2)
    c = 0._dp
    f = -3._dp*aplummer**2*u**5
 end select

end subroutine analytic

!-----------------------------------------------------------------------
!+
!  Hierarchy of n^3 root nodes on the cube from xmin of side box, with
!  a sphere of radius rsphere about the origin refined to level nlevel
!+
!-----------------------------------------------------------------------
subroutine make_grid(g, n, xmin, box, periodic, nlevel, rsphere, nvar)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: n, nlevel, nvar
 real(dp), intent(in) :: xmin, box, rsphere
 logical, intent(in) :: periodic
 integer :: bc, ierr, niter
 logical :: changed

 bc = merge(bc_periodic, bc_outgoing, periodic)
 call amr_init(g, [n, n, n], [box/n, box/n, box/n], [xmin, xmin, xmin], [bc, bc, bc], nvar, 8, nlevel, 1, ierr)
 call amr_clear_tags()
 if (nlevel == 0) return
 call amr_set_sphere(1, [0._dp, 0._dp, 0._dp], rsphere, nlevel)
 changed = .true.
 niter = 0
 do while (changed .and. niter <= amr_maxlev)
    call amr_regrid(g, amr_tag_default, changed)
    niter = niter + 1
 enddo
 call amr_clear_tags()

end subroutine make_grid

!-----------------------------------------------------------------------
!+
!  Source and coefficient of analytic problem icase on every block;
!  u is zero inside and exact on the ghost nodes of the root
!+
!-----------------------------------------------------------------------
subroutine set_problem(g, icase)
 type(amr_grid), intent(inout) :: g
 integer, intent(in) :: icase
 integer :: id, i, j, k, lo
 real(dp) :: x(3), u, c, f

 do id = 0, g%nblk
    associate(b => g%blk(id))
       lo = lbound(b%u, 1)
       b%u = 0._dp
       do k = lo, b%nz + 1 - lo
          do j = lo, b%ny + 1 - lo
             do i = lo, b%nx + 1 - lo
                call b%coord(i, j, k, x(1), x(2), x(3))
                call analytic(icase, x, u, c, f)
                b%u(i, j, k, ell_rhs) = f
                b%u(i, j, k, ell_coef) = c
                if (id == 0 .and. (any([i, j, k] < 1) .or. any([i, j, k] > [b%nx, b%ny, b%nz]))) b%u(i, j, k, ell_u) = u
             enddo
          enddo
       enddo
    end associate
 enddo

end subroutine set_problem

!-----------------------------------------------------------------------
!+
!  Largest error of u against analytic problem icase over the nodes not
!  covered by a finer level
!+
!-----------------------------------------------------------------------
real(dp) function max_error(g, icase) result(err)
 type(amr_grid), intent(in) :: g
 integer, intent(in) :: icase
 logical, allocatable :: mask(:,:,:)
 integer :: id, i, j, k
 real(dp) :: x(3), u, c, f

 err = 0._dp
 do id = 0, g%nblk
    associate(b => g%blk(id))
       allocate(mask(b%nx, b%ny, b%nz))
       call amr_covered(g, id, mask)
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                if (.not. mask(i, j, k)) cycle
                call b%coord(i, j, k, x(1), x(2), x(3))
                call analytic(icase, x, u, c, f)
                err = max(err, abs(b%u(i, j, k, ell_u) - u))
             enddo
          enddo
       enddo
       deallocate(mask)
    end associate
 enddo

end function max_error

!-----------------------------------------------------------------------
!+
!  Gaussian with a variable coefficient and fixed boundary values, on
!  uniform meshes and with a refined sphere
!+
!-----------------------------------------------------------------------
subroutine test_fixed(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 type(elliptic_t) :: e
 integer :: ires, nlevel, n, ncycle, ierr, nfail(1), ncycmax
 real(dp) :: err(2, 0:1), res

 e%bc = ell_fixed
 ncycmax = 0
 do nlevel = 0, 1
    do ires = 1, 2
       n = 16*2**ires
       call make_grid(g, n, -3._dp, 6._dp, .false., nlevel, 1.2_dp, ell_nvar)
       call set_problem(g, igauss)
       call elliptic_solve(e, g, 1.e-10_dp, 30, ncycle, res, ierr)
       err(ires, nlevel) = max_error(g, igauss)
       ncycmax = max(ncycmax, ncycle)
       write(*,'(3x,a,i3,a,i2,a,i3,a,es9.2,a,es9.2)') 'n = ', n, ', levels ', g%nlev, ': cycles ', ncycle, &
            ', residual ', res, ', error ', err(ires, nlevel)
       call checkval(ierr, 0, 0, nfail(1), 'elliptic solve converged')
       call update_test_scores(ntests, nfail, npass)
       call amr_destroy(g)
    enddo
 enddo
 call checkval(err(1, 0)/err(2, 0), 16._dp, 2.5_dp, nfail(1), 'fourth-order convergence on a uniform mesh')
 call update_test_scores(ntests, nfail, npass)
 call checkval(err(1, 1)/err(2, 1), 16._dp, 4._dp, nfail(1), 'fourth-order convergence with a refined sphere')
 call update_test_scores(ntests, nfail, npass)
 call checkval(err(1, 1) < 0.3_dp*err(1, 0), .true., nfail(1), 'refinement lowers the error')
 call update_test_scores(ntests, nfail, npass)
 call checkval(ncycmax <= 14, .true., nfail(1), 'ten decades in at most 14 cycles')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_fixed

!-----------------------------------------------------------------------
!+
!  Periodic problem without the coefficient: the solution of zero mean
!+
!-----------------------------------------------------------------------
subroutine test_periodic(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 type(elliptic_t) :: e
 integer :: ires, n, ncycle, ierr, nfail(1)
 real(dp) :: err(2), res

 e%bc = ell_periodic
 do ires = 1, 2
    n = 8*2**ires
    call make_grid(g, n, 0._dp, 1._dp, .true., 0, 0._dp, ell_nvar)
    call set_problem(g, iperiodic)
    call elliptic_solve(e, g, 1.e-10_dp, 30, ncycle, res, ierr)
    err(ires) = max_error(g, iperiodic)
    write(*,'(3x,a,i3,a,i3,a,es9.2,a,es9.2)') 'periodic, n = ', n, ': cycles ', ncycle, ', residual ', res, &
         ', error ', err(ires)
    call checkval(ierr, 0, 0, nfail(1), 'periodic elliptic solve converged')
    call update_test_scores(ntests, nfail, npass)
    call amr_destroy(g)
 enddo
 call checkval(err(1)/err(2), 16._dp, 3._dp, nfail(1), 'fourth-order convergence of the periodic solve')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_periodic

!-----------------------------------------------------------------------
!+
!  Plummer potential with the fall-off boundary condition and two
!  levels of refinement: the error is that of the boundary condition,
!  which neglects terms beyond the monopole
!+
!-----------------------------------------------------------------------
subroutine test_falloff(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 type(elliptic_t) :: e
 integer :: ncycle, ierr, nfail(1), nlevel
 real(dp) :: err, res

 e%bc = ell_falloff
 do nlevel = 0, 2
    if (nlevel > 0) call amr_destroy(g)
    call make_grid(g, 32, -8._dp, 16._dp, .false., nlevel, 1._dp, ell_nvar)
    call set_problem(g, iplummer)
    call elliptic_solve(e, g, 1.e-10_dp, 30, ncycle, res, ierr)
    err = max_error(g, iplummer)
    write(*,'(3x,a,i2,a,i3,a,es9.2,a,es9.2)') 'fall-off, levels ', g%nlev, ': cycles ', ncycle, ', residual ', res, &
         ', error ', err
    call checkval(ierr, 0, 0, nfail(1), 'elliptic solve with fall-off converged')
    call update_test_scores(ntests, nfail, npass)
 enddo
 call checkval(err, 0._dp, 2.e-3_dp, nfail(1), 'Plummer potential with the fall-off condition')
 call update_test_scores(ntests, nfail, npass)
 call amr_destroy(g)

end subroutine test_falloff

!-----------------------------------------------------------------------
!+
!  alpha = 2 r/m and beta = alpha^7 Abar_ij Abar^ij/8 of a Bowen-York
!  puncture of bare mass m and momentum p at the origin, at the point x
!+
!-----------------------------------------------------------------------
pure subroutine puncture_coefficients(m, p, x, alpha, beta)
 real(dp), intent(in) :: m, p(3), x(3)
 real(dp), intent(out) :: alpha, beta
 real(dp) :: r, pn

 r = norm2(x)
 alpha = 2._dp*r/m
 beta = 0._dp
 if (r <= 0._dp) return
 pn = dot_product(p, x)/r
 beta = alpha**7*4.5_dp*(dot_product(p, p) + 2._dp*pn**2)/r**4/8._dp

end subroutine puncture_coefficients

!-----------------------------------------------------------------------
!+
!  Linearised problem of one Newton step for the regular part u of the
!  conformal factor, Laplacian(u) + S(u) = 0 with
!  S = beta (1 + alpha (1 + u))^-7: sets c = -dS/du and f = -S on every
!  block (the caller adds -c u)
!+
!-----------------------------------------------------------------------
subroutine set_newton_step(g, m, p)
 type(amr_grid), intent(inout) :: g
 real(dp), intent(in) :: m, p(3)
 integer :: id, i, j, k
 real(dp) :: x(3), alpha, beta, s

 do id = 0, g%nblk
    associate(b => g%blk(id))
       do k = 1, b%nz
          do j = 1, b%ny
             do i = 1, b%nx
                call b%coord(i, j, k, x(1), x(2), x(3))
                call puncture_coefficients(m, p, x, alpha, beta)
                s = 1._dp + alpha*(1._dp + b%u(i, j, k, ipsi))
                b%u(i, j, k, ell_coef) = 7._dp*alpha*beta/s**8
                b%u(i, j, k, ell_rhs) = -beta/s**7
             enddo
          enddo
       enddo
    end associate
 enddo

end subroutine set_newton_step

!-----------------------------------------------------------------------
!+
!  Conformal factor of one Bowen-York puncture against the nested-box
!  solver: the regular part at the puncture (which gives the mass at
!  its other end) and the conformal factor away from it
!+
!-----------------------------------------------------------------------
subroutine test_puncture(ntests, npass)
 integer, intent(inout) :: ntests, npass
 type(amr_grid) :: g
 type(elliptic_t) :: e
 integer, parameter :: n = 32, nlevel = 4
 real(dp), parameter :: half = 16._dp
 real(dp) :: xp(3, 1), pp(3, 1), sp(3, 1), madm(1), m, res, resn, mend, u0, xpt(3), psi, psiref, aij(3, 3)
 integer :: ierr, ncycle, it, id, nfail(1), ic, jp(3)

 xp = 0._dp
 sp = 0._dp
 pp(:, 1) = [0._dp, 0.3_dp, 0._dp]
 madm = 1._dp
 call puncture_solve(1, xp, pp, sp, madm, 1._dp, 24, 6, 1.e-8_dp, ierr)
 call checkval(ierr, 0, 0, nfail(1), 'nested-box puncture solve')
 call update_test_scores(ntests, nfail, npass)
 m = puncture_bare_mass(1)

 e%bc = ell_falloff
 call make_grid(g, n, -half, 2._dp*half, .false., nlevel, 1._dp, ipsi)
 do id = 0, g%nblk
    g%blk(id)%u = 0._dp
 enddo
 ! Newton iterations: the unknown of each linear solve is the whole of
 ! u, since Laplacian(u) is linear: Lap(u_new) - c u_new = -S - c u
 do it = 1, 12
    call set_newton_step(g, m, pp(:, 1))
    do id = 0, g%nblk
       associate(b => g%blk(id))
          b%u(:,:,:,ell_rhs) = b%u(:,:,:,ell_rhs) - b%u(:,:,:,ell_coef)*b%u(:,:,:,ipsi)
          b%u(:,:,:,ell_u) = b%u(:,:,:,ipsi)
       end associate
    enddo
    call elliptic_solve(e, g, 1.e-3_dp, 30, ncycle, res, ierr, tolabs=1.e-12_dp)
    resn = 0._dp
    do id = 0, g%nblk
       associate(b => g%blk(id))
          resn = max(resn, maxval(abs(b%u(1:b%nx, 1:b%ny, 1:b%nz, ell_u) - b%u(1:b%nx, 1:b%ny, 1:b%nz, ipsi))))
          b%u(:,:,:,ipsi) = b%u(:,:,:,ell_u)
       end associate
    enddo
    if (resn < 1.e-10_dp) exit
 enddo
 ! the puncture is node n/2 + 1 of the root, and the first node of the
 ! block of the finest level whose corner is at the origin
 u0 = g%blk(0)%u(n/2 + 1, n/2 + 1, n/2 + 1, ipsi)
 ic = 0
 do id = g%first(g%nlev - 1), g%last(g%nlev - 1)
    associate(b => g%blk(id))
       if (abs(b%x0) + abs(b%y0) + abs(b%z0) < 1.e-12_dp) then
          u0 = b%u(1, 1, 1, ipsi)
          ic = ic + 1
       endif
    end associate
 enddo
 mend = m*(1._dp + u0)
 write(*,'(3x,a,i2,a,i3,a,es9.2)') 'puncture: levels ', g%nlev, ', Newton iterations ', it, ', last change ', resn
 ! conformal factor at a root node away from the puncture
 jp = n/2 + 1 + [6, 3, 0]
 call g%blk(0)%coord(jp(1), jp(2), jp(3), xpt(1), xpt(2), xpt(3))
 call puncture_adm_at(xpt, psiref, aij)
 psi = 1._dp + m/(2._dp*norm2(xpt)) + g%blk(0)%u(jp(1), jp(2), jp(3), ipsi)
 write(*,'(3x,a,f10.6,a,f10.6,a,f10.6,a,f10.6)') 'mass at the puncture ', mend, ' (nested boxes ', madm(1), &
      '), psi at r = 6.7: ', psi, ' against ', psiref
 call checkval(ic, 1, 0, nfail(1), 'finest block at the puncture')
 call update_test_scores(ntests, nfail, npass)
 call checkval(mend, madm(1), 2.e-4_dp, nfail(1), 'mass at the puncture against the nested-box solver')
 call update_test_scores(ntests, nfail, npass)
 call checkval(psi, psiref, 2.e-4_dp, nfail(1), 'conformal factor against the nested-box solver')
 call update_test_scores(ntests, nfail, npass)
 call amr_destroy(g)

end subroutine test_puncture

end module test_elliptic
