!--------------------------------------------------------------------------!
! NR code — finite-difference and dissipation unit tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_fd
!
! Tests for centred FD operators (orders 2, 4 and 6), lopsided upwind
! stencils and Kreiss-Oliger dissipation.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, fd_operators, dissipation, testutils
!
 use kinds, only: dp
 use mesh_base, only: bc_periodic
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use fd_operators, only: fd_ddx, fd_ddy, fd_ddz, fd_d2dx2, fd_d2dy2, fd_d2dz2, &
      fd_d2dxdy, fd_d2dxdz, fd_d2dydz, fd_stencil_lopsided, fd_slab, fd_rmax
 use dissipation, only: dissipation_ko_rate
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_fd_all

 private

 real(dp), parameter :: pi = 4._dp * atan(1._dp)

contains

!-----------------------------------------------------------------------
!+
!  Run all finite-difference and dissipation tests
!+
!-----------------------------------------------------------------------
subroutine test_fd_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 call test_fd_sin_accuracy(ntests, npass)
 call test_fd_mixed_accuracy(ntests, npass)
 call test_fd_convergence(ntests, npass)
 call test_fd_mixed_convergence(ntests, npass)
 call test_fd_lopsided_convergence(ntests, npass)
 call test_ko_linear(ntests, npass)
 call test_ko_symbol(ntests, npass)

end subroutine test_fd_all

!-----------------------------------------------------------------------
!+
!  Populate a sinusoidal test field and fill periodic ghosts
!+
!-----------------------------------------------------------------------
subroutine fill_sin_field(m, ivar, kx, ky, kz)
 type(cartesian_mesh), intent(inout) :: m
 integer, intent(in) :: ivar
 real(dp), intent(in) :: kx, ky, kz
 integer :: i, j, k
 real(dp) :: x, y, z

 do k = 1, m%nz
    do j = 1, m%ny
       do i = 1, m%nx
          call m%coord(i, j, k, x, y, z)
          m%u(i, j, k, ivar) = sin(kx*x + ky*y + kz*z)
       enddo
    enddo
 enddo
 call m%fill_ghosts()

end subroutine fill_sin_field

!-----------------------------------------------------------------------
!+
!  Wavenumbers for periodic modes on a uniform Cartesian mesh
!+
!-----------------------------------------------------------------------
subroutine periodic_wavenumbers(m, mode_x, mode_y, mode_z, kx, ky, kz)
 type(cartesian_mesh), intent(in) :: m
 integer, intent(in) :: mode_x, mode_y, mode_z
 real(dp), intent(out) :: kx, ky, kz
 real(dp) :: lx, ly, lz

 lx = real(m%nx, dp) * m%dx
 ly = real(m%ny, dp) * m%dy
 lz = real(m%nz, dp) * m%dz
 kx = 2._dp * pi * real(mode_x, dp) / lx
 ky = 2._dp * pi * real(mode_y, dp) / ly
 kz = 2._dp * pi * real(mode_z, dp) / lz

end subroutine periodic_wavenumbers

!-----------------------------------------------------------------------
!+
!  L2 norm of the difference between two interior arrays
!+
!-----------------------------------------------------------------------
function l2_error(a, b) result(err)
 real(dp), intent(in) :: a(:,:,:), b(:,:,:)
 real(dp) :: err
 integer :: n

 n = size(a)
 if (n == 0) then
    err = 0._dp
    return
 endif
 err = sqrt(sum((a - b)**2) / real(n, dp))

end function l2_error

!-----------------------------------------------------------------------
!+
!  Analytic first and second derivatives of sin(k·x) at interior points
!+
!-----------------------------------------------------------------------
subroutine analytic_sin_derivs(m, kx, ky, kz, dfdx, dfdy, dfdz, d2fdx2, d2fdy2, d2fdz2)
 type(cartesian_mesh), intent(in) :: m
 real(dp), intent(in) :: kx, ky, kz
 real(dp), allocatable, intent(out) :: dfdx(:,:,:), dfdy(:,:,:), dfdz(:,:,:)
 real(dp), allocatable, intent(out) :: d2fdx2(:,:,:), d2fdy2(:,:,:), d2fdz2(:,:,:)
 integer :: i, j, k
 real(dp) :: x, y, z, phase, sval, cval

 allocate(dfdx(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(dfdy(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(dfdz(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(d2fdx2(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(d2fdy2(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(d2fdz2(1:m%nx, 1:m%ny, 1:m%nz))

 do k = 1, m%nz
    do j = 1, m%ny
       do i = 1, m%nx
          call m%coord(i, j, k, x, y, z)
          phase = kx*x + ky*y + kz*z
          sval = sin(phase)
          cval = cos(phase)
          dfdx(i, j, k) = kx * cval
          dfdy(i, j, k) = ky * cval
          dfdz(i, j, k) = kz * cval
          d2fdx2(i, j, k) = -kx*kx * sval
          d2fdy2(i, j, k) = -ky*ky * sval
          d2fdz2(i, j, k) = -kz*kz * sval
       enddo
    enddo
 enddo

end subroutine analytic_sin_derivs

!-----------------------------------------------------------------------
!+
!  Compare FD derivatives to analytic sin(k·x) for orders 2 and 4
!+
!-----------------------------------------------------------------------
subroutine test_fd_sin_accuracy(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nord
 real(dp) :: kx, ky, kz
 real(dp), allocatable :: dfdx(:,:,:), dfdy(:,:,:), dfdz(:,:,:)
 real(dp), allocatable :: d2fdx2(:,:,:), d2fdy2(:,:,:), d2fdz2(:,:,:)
 real(dp), allocatable :: ax(:,:,:), ay(:,:,:), az(:,:,:)
 real(dp), allocatable :: a2x(:,:,:), a2y(:,:,:), a2z(:,:,:)
 real(dp) :: err

 write(*,'(/,a)') '--> testing FD accuracy on sin(k·x)'

 call mesh_cartesian_init(m, nx=64, ny=64, nz=64, nghost=3, nvar=1, &
      dx=1._dp/64._dp, dy=1._dp/64._dp, dz=1._dp/64._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 call periodic_wavenumbers(m, 1, 1, 1, kx, ky, kz)
 call fill_sin_field(m, 1, kx, ky, kz)
 call analytic_sin_derivs(m, kx, ky, kz, ax, ay, az, a2x, a2y, a2z)

 do nord = 2, 4, 2
    call fd_ddx(m, 1, dfdx, order=nord)
    call fd_ddy(m, 1, dfdy, order=nord)
    call fd_ddz(m, 1, dfdz, order=nord)
    call fd_d2dx2(m, 1, d2fdx2, order=nord)
    call fd_d2dy2(m, 1, d2fdy2, order=nord)
    call fd_d2dz2(m, 1, d2fdz2, order=nord)

    err = l2_error(dfdx, ax)
    if (nord == 2) then
       ! absolute tol (val=0): observed L2 ~ 7e-3 on 64^3 periodic sin mode
       call checkval(err, 0._dp, 8.3d-3, nfail(1), 'fd d/dx order 2 L2')
    else
       ! observed L2 ~ 1.4e-5
       call checkval(err, 0._dp, 1.6d-5, nfail(1), 'fd d/dx order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)

    err = l2_error(dfdy, ay)
    if (nord == 2) then
       call checkval(err, 0._dp, 8.3d-3, nfail(1), 'fd d/dy order 2 L2')
    else
       call checkval(err, 0._dp, 1.6d-5, nfail(1), 'fd d/dy order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)

    err = l2_error(dfdz, az)
    if (nord == 2) then
       call checkval(err, 0._dp, 8.3d-3, nfail(1), 'fd d/dz order 2 L2')
    else
       call checkval(err, 0._dp, 1.6d-5, nfail(1), 'fd d/dz order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)

    err = l2_error(d2fdx2, a2x)
    if (nord == 2) then
       ! observed L2 ~ 2.2e-2
       call checkval(err, 0._dp, 2.6d-2, nfail(1), 'fd d2/dx2 order 2 L2')
    else
       ! observed L2 ~ 2.9e-5
       call checkval(err, 0._dp, 3.4d-5, nfail(1), 'fd d2/dx2 order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)
 enddo

 call mesh_cartesian_destroy(m)

end subroutine test_fd_sin_accuracy

!-----------------------------------------------------------------------
!+
!  Analytic mixed second derivatives of sin(k·x) at interior points
!+
!-----------------------------------------------------------------------
subroutine analytic_sin_mixed_derivs(m, kx, ky, kz, d2fdxdy, d2fdxdz, d2fdydz)
 type(cartesian_mesh), intent(in) :: m
 real(dp), intent(in) :: kx, ky, kz
 real(dp), allocatable, intent(out) :: d2fdxdy(:,:,:), d2fdxdz(:,:,:), d2fdydz(:,:,:)
 integer :: i, j, k
 real(dp) :: x, y, z, phase, sval

 if (allocated(d2fdxdy)) deallocate(d2fdxdy)
 if (allocated(d2fdxdz)) deallocate(d2fdxdz)
 if (allocated(d2fdydz)) deallocate(d2fdydz)
 allocate(d2fdxdy(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(d2fdxdz(1:m%nx, 1:m%ny, 1:m%nz))
 allocate(d2fdydz(1:m%nx, 1:m%ny, 1:m%nz))

 do k = 1, m%nz
    do j = 1, m%ny
       do i = 1, m%nx
          call m%coord(i, j, k, x, y, z)
          phase = kx*x + ky*y + kz*z
          sval = sin(phase)
          d2fdxdy(i, j, k) = -kx*ky * sval
          d2fdxdz(i, j, k) = -kx*kz * sval
          d2fdydz(i, j, k) = -ky*kz * sval
       enddo
    enddo
 enddo

end subroutine analytic_sin_mixed_derivs

!-----------------------------------------------------------------------
!+
!  Compare mixed FD derivatives to analytic sin(k·x) for orders 2 and 4
!+
!-----------------------------------------------------------------------
subroutine test_fd_mixed_accuracy(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nord
 real(dp) :: kx, ky, kz
 real(dp), allocatable :: d2fdxdy(:,:,:), d2fdxdz(:,:,:), d2fdydz(:,:,:)
 real(dp), allocatable :: ax(:,:,:), ay(:,:,:), az(:,:,:)
 real(dp) :: err

 write(*,'(/,a)') '--> testing mixed FD accuracy on sin(k·x)'

 ! same mode (1,1,1) as test_fd_sin_accuracy, so tolerances are directly
 ! comparable to the pure-derivative tests above. The truncation error of
 ! the mixed stencil is -(dx^2/6)(f_xxxy+f_xyyy)+O(dx^4); for kx=ky this is
 ! ~4x the pure d2/dx2 truncation, confirmed against an independent
 ! Taylor-series calculation (predicted 8.97e-2, measured 8.96e-2 at nx=64,
 ! order 2; predicted/measured agree to 4 s.f. at order 4 too), so this is
 ! genuine discretisation error, not a bug.
 call mesh_cartesian_init(m, nx=64, ny=64, nz=64, nghost=3, nvar=1, &
      dx=1._dp/64._dp, dy=1._dp/64._dp, dz=1._dp/64._dp, &
      x0=0._dp, y0=0._dp, z0=0._dp, bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 call periodic_wavenumbers(m, 1, 1, 1, kx, ky, kz)
 call fill_sin_field(m, 1, kx, ky, kz)
 call analytic_sin_mixed_derivs(m, kx, ky, kz, ax, ay, az)

 do nord = 2, 4, 2
    call fd_d2dxdy(m, 1, d2fdxdy, order=nord)
    call fd_d2dxdz(m, 1, d2fdxdz, order=nord)
    call fd_d2dydz(m, 1, d2fdydz, order=nord)

    err = l2_error(d2fdxdy, ax)
    if (nord == 2) then
       ! observed L2 ~ 8.96e-2; tol ~15% above
       call checkval(err, 0._dp, 1.03d-1, nfail(1), 'fd d2/dxdy order 2 L2')
    else
       ! observed L2 ~ 1.73e-4
       call checkval(err, 0._dp, 2.0d-4, nfail(1), 'fd d2/dxdy order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)

    err = l2_error(d2fdxdz, ay)
    if (nord == 2) then
       call checkval(err, 0._dp, 1.03d-1, nfail(1), 'fd d2/dxdz order 2 L2')
    else
       call checkval(err, 0._dp, 2.0d-4, nfail(1), 'fd d2/dxdz order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)

    err = l2_error(d2fdydz, az)
    if (nord == 2) then
       call checkval(err, 0._dp, 1.03d-1, nfail(1), 'fd d2/dydz order 2 L2')
    else
       call checkval(err, 0._dp, 2.0d-4, nfail(1), 'fd d2/dydz order 4 L2')
    endif
    call update_test_scores(ntests, nfail, npass)
 enddo

 call mesh_cartesian_destroy(m)

end subroutine test_fd_mixed_accuracy

!-----------------------------------------------------------------------
!+
!  L2 FD error for one derivative on a cubic periodic mesh
!+
!-----------------------------------------------------------------------
subroutine fd_deriv_error_on_mesh(nx, nord, use_d2, err)
 integer, intent(in) :: nx, nord
 logical, intent(in) :: use_d2
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: m
 real(dp) :: kx, ky, kz, dx
 real(dp), allocatable :: fdarr(:,:,:), ax(:,:,:)
 real(dp), allocatable :: ay(:,:,:), az(:,:,:), a2x(:,:,:), a2y(:,:,:), a2z(:,:,:)

 dx = 1._dp / real(nx, dp)

 call mesh_cartesian_init(m, nx=nx, ny=nx, nz=nx, nghost=3, nvar=1, &
      dx=dx, dy=dx, dz=dx, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 call periodic_wavenumbers(m, 1, 1, 1, kx, ky, kz)
 call fill_sin_field(m, 1, kx, ky, kz)
 call analytic_sin_derivs(m, kx, ky, kz, ax, ay, az, a2x, a2y, a2z)

 if (use_d2) then
    call fd_d2dx2(m, 1, fdarr, order=nord)
    err = l2_error(fdarr, a2x)
 else
    call fd_ddx(m, 1, fdarr, order=nord)
    err = l2_error(fdarr, ax)
 endif

 call mesh_cartesian_destroy(m)

end subroutine fd_deriv_error_on_mesh

!-----------------------------------------------------------------------
!+
!  L2 FD error for one mixed second derivative on a cubic periodic mesh
!+
!-----------------------------------------------------------------------
subroutine fd_mixed_deriv_error_on_mesh(nx, nord, which, err)
 integer, intent(in) :: nx, nord
 character(len=*), intent(in) :: which
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: m
 real(dp) :: kx, ky, kz, dx
 real(dp), allocatable :: fdarr(:,:,:), ax(:,:,:), ay(:,:,:), az(:,:,:)

 dx = 1._dp / real(nx, dp)

 call mesh_cartesian_init(m, nx=nx, ny=nx, nz=nx, nghost=3, nvar=1, &
      dx=dx, dy=dx, dz=dx, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 call periodic_wavenumbers(m, 1, 1, 1, kx, ky, kz)
 call fill_sin_field(m, 1, kx, ky, kz)
 call analytic_sin_mixed_derivs(m, kx, ky, kz, ax, ay, az)

 select case (trim(which))
 case ('dxdy')
    call fd_d2dxdy(m, 1, fdarr, order=nord)
    err = l2_error(fdarr, ax)
 case ('dxdz')
    call fd_d2dxdz(m, 1, fdarr, order=nord)
    err = l2_error(fdarr, ay)
 case default
    call fd_d2dydz(m, 1, fdarr, order=nord)
    err = l2_error(fdarr, az)
 end select

 call mesh_cartesian_destroy(m)

end subroutine fd_mixed_deriv_error_on_mesh

!-----------------------------------------------------------------------
!+
!  Halving dx should quarter error (2nd order) or divide by 16 (4th order)
!+
!-----------------------------------------------------------------------
subroutine test_fd_mixed_convergence_one(ntests, npass, nord, which, label, expect_ratio, tol)
 integer, intent(inout) :: ntests, npass
 integer, intent(in) :: nord
 character(len=*), intent(in) :: which
 character(len=*), intent(in) :: label
 real(dp), intent(in) :: expect_ratio, tol
 integer :: nfail(1)
 integer, parameter :: nx_coarse = 32, nx_fine = 64
 real(dp) :: err_coarse, err_fine, ratio

 call fd_mixed_deriv_error_on_mesh(nx_coarse, nord, which, err_coarse)
 call fd_mixed_deriv_error_on_mesh(nx_fine, nord, which, err_fine)

 if (err_fine > 0._dp) then
    ratio = err_coarse / err_fine
 else
    ratio = 0._dp
 endif

 call checkval(ratio, expect_ratio, tol, nfail(1), label)
 call update_test_scores(ntests, nfail, npass)

end subroutine test_fd_mixed_convergence_one

!-----------------------------------------------------------------------
!+
!  Refinement study for mixed second derivatives: confirms the measured
!  L2 errors above are genuine order-2/order-4 truncation error and not
!  an accidental cancellation or a wrong stencil coefficient
!+
!-----------------------------------------------------------------------
subroutine test_fd_mixed_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing mixed FD convergence (halve dx, check error ratio)'

 call test_fd_mixed_convergence_one(ntests, npass, nord=2, which='dxdy', &
      label='fd d2/dxdy halves dx quarters err (order 2)', expect_ratio=4._dp, tol=4.5d-3)
 call test_fd_mixed_convergence_one(ntests, npass, nord=2, which='dxdz', &
      label='fd d2/dxdz halves dx quarters err (order 2)', expect_ratio=4._dp, tol=4.5d-3)
 call test_fd_mixed_convergence_one(ntests, npass, nord=2, which='dydz', &
      label='fd d2/dydz halves dx quarters err (order 2)', expect_ratio=4._dp, tol=4.5d-3)

 call test_fd_mixed_convergence_one(ntests, npass, nord=4, which='dxdy', &
      label='fd d2/dxdy halves dx sixteenths err (order 4)', expect_ratio=16._dp, tol=4.2d-3)
 call test_fd_mixed_convergence_one(ntests, npass, nord=4, which='dxdz', &
      label='fd d2/dxdz halves dx sixteenths err (order 4)', expect_ratio=16._dp, tol=4.2d-3)
 call test_fd_mixed_convergence_one(ntests, npass, nord=4, which='dydz', &
      label='fd d2/dydz halves dx sixteenths err (order 4)', expect_ratio=16._dp, tol=4.2d-3)

 call test_fd_mixed_convergence_one(ntests, npass, nord=6, which='dxdy', &
      label='fd d2/dxdy halves dx err/64 (order 6)', expect_ratio=64._dp, tol=3.d-2)
 call test_fd_mixed_convergence_one(ntests, npass, nord=6, which='dydz', &
      label='fd d2/dydz halves dx err/64 (order 6)', expect_ratio=64._dp, tol=3.d-2)

end subroutine test_fd_mixed_convergence

!-----------------------------------------------------------------------
!+
!  Halving dx should quarter error (2nd order) or divide by 16 (4th order)
!+
!-----------------------------------------------------------------------
subroutine test_fd_convergence_one(ntests, npass, nord, use_d2, label, expect_ratio, tol)
 integer, intent(inout) :: ntests, npass
 integer, intent(in) :: nord
 logical, intent(in) :: use_d2
 character(len=*), intent(in) :: label
 real(dp), intent(in) :: expect_ratio, tol
 integer :: nfail(1)
 integer, parameter :: nx_coarse = 32, nx_fine = 64
 real(dp) :: err_coarse, err_fine, ratio

 call fd_deriv_error_on_mesh(nx_coarse, nord, use_d2, err_coarse)
 call fd_deriv_error_on_mesh(nx_fine, nord, use_d2, err_fine)

 if (err_fine > 0._dp) then
    ratio = err_coarse / err_fine
 else
    ratio = 0._dp
 endif

 call checkval(ratio, expect_ratio, tol, nfail(1), label)
 call update_test_scores(ntests, nfail, npass)

end subroutine test_fd_convergence_one

!-----------------------------------------------------------------------
!+
!  Refinement study: second-order operators quarter error when dx is halved
!+
!-----------------------------------------------------------------------
subroutine test_fd_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing FD convergence (halve dx, check error ratio)'

 ! 2nd-order centred stencils: error ~ dx^2, so halving dx gives ratio 4
 ! checkval uses relative error |ratio-expect|/|expect| when expect /= 0
 call test_fd_convergence_one(ntests, npass, nord=2, use_d2=.false., &
      label='fd d/dx halves dx quarters err (order 2)', expect_ratio=4._dp, tol=1.7d-3)
 call test_fd_convergence_one(ntests, npass, nord=2, use_d2=.true., &
      label='fd d2/dx2 halves dx quarters err (order 2)', expect_ratio=4._dp, tol=1.2d-3)

 call test_fd_convergence_one(ntests, npass, nord=4, use_d2=.false., &
      label='fd d/dx halves dx sixteenths err (order 4)', expect_ratio=16._dp, tol=4.2d-3)
 call test_fd_convergence_one(ntests, npass, nord=4, use_d2=.true., &
      label='fd d2/dx2 halves dx sixteenths err (order 4)', expect_ratio=16._dp, tol=3.2d-3)

 call test_fd_convergence_one(ntests, npass, nord=6, use_d2=.false., &
      label='fd d/dx halves dx err/64 (order 6)', expect_ratio=64._dp, tol=3.d-2)
 call test_fd_convergence_one(ntests, npass, nord=6, use_d2=.true., &
      label='fd d2/dx2 halves dx err/64 (order 6)', expect_ratio=64._dp, tol=3.d-2)

end subroutine test_fd_convergence

!-----------------------------------------------------------------------
!+
!  Lopsided first derivatives of sin(k x) along an x-pencil, leaning
!  towards +x (w) and -x (-w(-m)): the largest error of either on a
!  periodic mesh of nx nodes
!+
!-----------------------------------------------------------------------
subroutine lopsided_error_on_mesh(nx, nord, err)
 integer, intent(in) :: nx, nord
 real(dp), intent(out) :: err
 type(cartesian_mesh) :: m
 real(dp) :: kx, ky, kz, dx, x, y, z, w(-fd_rmax:fd_rmax), den
 real(dp), allocatable :: dplus(:), dminus(:)
 integer :: i, lo

 dx = 1._dp / real(nx, dp)
 call mesh_cartesian_init(m, nx=nx, ny=8, nz=8, nghost=4, nvar=1, &
      dx=dx, dy=dx, dz=dx, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()
 call periodic_wavenumbers(m, 1, 0, 0, kx, ky, kz)
 call fill_sin_field(m, 1, kx, ky, kz)
 allocate(dplus(nx), dminus(nx))
 call fd_stencil_lopsided(nord, w, den)
 lo = lbound(m%u, 1)
 call fd_slab(m%u, lo, 1, nx, 1, 1, 1, 1, 1, 1, w, 1._dp/(den*dx), dplus)
 call fd_slab(m%u, lo, 1, nx, 1, 1, 1, 1, 1, 1, -w(fd_rmax:-fd_rmax:-1), 1._dp/(den*dx), dminus)
 err = 0._dp
 do i = 1, nx
    call m%coord(i, 1, 1, x, y, z)
    err = max(err, abs(dplus(i) - kx*cos(kx*x)), abs(dminus(i) - kx*cos(kx*x)))
 enddo
 call mesh_cartesian_destroy(m)

end subroutine lopsided_error_on_mesh

!-----------------------------------------------------------------------
!+
!  Lopsided (upwind) stencils converge at their order: halving dx divides
!  the error by 2^order, for orders 2, 4 and 6
!+
!-----------------------------------------------------------------------
subroutine test_fd_lopsided_convergence(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nord
 real(dp) :: err_coarse, err_fine
 character(len=48) :: label

 write(*,'(/,a)') '--> testing lopsided FD convergence (halve dx, check error ratio)'
 do nord = 2, 6, 2
    call lopsided_error_on_mesh(32, nord, err_coarse)
    call lopsided_error_on_mesh(64, nord, err_fine)
    write(label, '(a,i1,a)') 'fd lopsided d/dx order ', nord, ' error ratio'
    call checkval(err_coarse/err_fine, 2._dp**nord, 4.d-2, nfail(1), trim(label))
    call update_test_scores(ntests, nfail, npass)
 enddo

end subroutine test_fd_lopsided_convergence

!-----------------------------------------------------------------------
!+
!  Kreiss-Oliger rate vanishes on a constant field
!+
!-----------------------------------------------------------------------
subroutine test_ko_linear(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), i, j, k, imin, imax, jmin, jmax, kmin, kmax
 real(dp), allocatable :: rate(:,:,:)
 real(dp) :: maxrate

 write(*,'(/,a)') '--> testing Kreiss-Oliger on constant field'

 call mesh_cartesian_init(m, nx=16, ny=16, nz=16, nghost=3, nvar=1, &
      dx=0.1_dp, dy=0.1_dp, dz=0.1_dp, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()

 imin = 1 - m%nghost
 imax = m%nx + m%nghost
 jmin = 1 - m%nghost
 jmax = m%ny + m%nghost
 kmin = 1 - m%nghost
 kmax = m%nz + m%nghost

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          m%u(i, j, k, 1) = 7._dp
       enddo
    enddo
 enddo
 call m%fill_ghosts()

 call dissipation_ko_rate(m, 1, rate, eps=0.15_dp)
 maxrate = maxval(abs(rate))
 call checkval(maxrate, 0._dp, 1.d-12, nfail(1), 'ko constant max rate')
 call update_test_scores(ntests, nfail, npass)

 call mesh_cartesian_destroy(m)

end subroutine test_ko_linear

!-----------------------------------------------------------------------
!+
!  Kreiss-Oliger rate on a Fourier mode against the exact symbol
!  -eps sum_d sin^(2r)(k_d h_d / 2) / h_d, for fd_order 2 (r = 2),
!  4 (r = 3) and 6 (r = 4), at low and grid-scale wavenumbers
!+
!-----------------------------------------------------------------------
subroutine test_ko_symbol(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1), nord, r, imode, i, j, k
 integer, parameter :: modes(3, 2) = reshape([1, 1, 1, 8, 2, 1], [3, 2])
 real(dp), parameter :: eps = 0.15_dp
 real(dp) :: kx, ky, kz, symbol, err, x, y, z
 real(dp), allocatable :: rate(:,:,:)
 character(len=48) :: label

 write(*,'(/,a)') '--> testing Kreiss-Oliger Fourier symbol'

 call mesh_cartesian_init(m, nx=32, ny=8, nz=16, nghost=4, nvar=1, &
      dx=1._dp/32._dp, dy=0.5_dp/8._dp, dz=1._dp/16._dp, x0=0._dp, y0=0._dp, z0=0._dp, &
      bc_x=bc_periodic, bc_y=bc_periodic, bc_z=bc_periodic)
 call m%allocate_fields()

 do nord = 2, 6, 2
    r = nord / 2 + 1
    do imode = 1, 2
       call periodic_wavenumbers(m, modes(1, imode), modes(2, imode), modes(3, imode), kx, ky, kz)
       call fill_sin_field(m, 1, kx, ky, kz)
       call dissipation_ko_rate(m, 1, rate, eps=eps, order=nord)
       symbol = -eps * (sin(0.5_dp*kx*m%dx)**(2*r) / m%dx + sin(0.5_dp*ky*m%dy)**(2*r) / m%dy &
                        + sin(0.5_dp*kz*m%dz)**(2*r) / m%dz)
       err = 0._dp
       do k = 1, m%nz
          do j = 1, m%ny
             do i = 1, m%nx
                call m%coord(i, j, k, x, y, z)
                err = max(err, abs(rate(i, j, k) - symbol * sin(kx*x + ky*y + kz*z)))
             enddo
          enddo
       enddo
       write(label, '(a,i1,a,i1)') 'ko symbol fd_order ', nord, ' mode ', imode
       ! relative to the symbol, which is ~(k h/2)^(2r) and so ~1e-8 for the
       ! smooth mode at r = 4, the round-off of the sum is ~1e-12
       call checkval(err / abs(symbol), 0._dp, 1.d-10, nfail(1), trim(label))
       call update_test_scores(ntests, nfail, npass)
    enddo
 enddo

 call mesh_cartesian_destroy(m)

end subroutine test_ko_symbol

end module test_fd
