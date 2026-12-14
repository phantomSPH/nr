!--------------------------------------------------------------------------!
! NR code — unit tests of the transverse-traceless field on a mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_ttfield
!
! Tests of the mesh operators, the transverse-traceless projector, the
! particle-mesh transfer and the free wave equation.
!
! :References: notes D3 (nrsph repository, docs/)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, tt_projection, particle_mesh, tt_field,
!   testutils
!
 use kinds,         only: dp
 use mesh_fd,       only: mesh_t, mesh_gradient, mesh_laplacian, mesh_second, deriv_symbol, laplacian_symbol, &
                          mesh_set_patches, mesh_node, mesh_weight
 use tt_projection, only: tt_project, poisson_periodic, tensor_dot, ipack
 use particle_mesh, only: deposit, interpolate
 use tt_field,      only: tt_field_energy, tt_field_kick, tt_field_drift, tt_field_static
 use testutils,     only: checkval, update_test_scores
 implicit none

 public :: test_ttfield_all, random_field

 private

 real(dp), parameter :: twopi = 6.283185307179586476925286766559_dp

contains

!-----------------------------------------------------------------------
!+
!  Run all tests of the field on the mesh
!+
!-----------------------------------------------------------------------
subroutine test_ttfield_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing transverse-traceless field on a mesh'
 call test_stencils(ntests, npass)
 call test_isolated_stencils(ntests, npass)
 call test_patch_stencils(ntests, npass)
 call test_projector(ntests, npass)
 call test_poisson(ntests, npass)
 call test_transfer(ntests, npass)
 call test_patch_transfer(ntests, npass)
 call test_free_wave(ntests, npass)

end subroutine test_ttfield_all

!-----------------------------------------------------------------------
!+
!  Reproducible field of random numbers in [-1,1]
!+
!-----------------------------------------------------------------------
subroutine random_field(f)
 real(dp), intent(out) :: f(:,:,:,:)
 integer, allocatable :: seed(:)
 integer :: nseed

 call random_seed(size=nseed)
 allocate(seed(nseed))
 seed = 12345
 call random_seed(put=seed)
 call random_number(f)
 f = 2._dp*f - 1._dp

end subroutine random_field

!-----------------------------------------------------------------------
!+
!  The stencils reproduce their Fourier symbols on a plane wave, and
!  the symbols converge to the continuum at the nominal order
!+
!-----------------------------------------------------------------------
subroutine test_stencils(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 type(mesh_t) :: mesh
 real(dp) :: f(n,n,n), g(n,n,n), df(n,n,n), theta, errd, errl, ratio
 integer  :: nfail(4), order, i

 nfail = 0
 do order = 2, 6, 2
    mesh = mesh_t(n=n, order=order, dx=0.3_dp)
    theta = twopi*3/n
    do i = 1, n
       f(i,:,:) = sin(theta*(i-1))
       g(i,:,:) = cos(theta*(i-1))
    enddo
    call mesh_gradient(mesh, f, 1, df)
    errd = maxval(abs(df - deriv_symbol(order, theta)/mesh%dx*g))
    call mesh_laplacian(mesh, f, df)
    errl = maxval(abs(df - laplacian_symbol(order, theta)/mesh%dx**2*f))
    call checkval(errd, 0._dp, 1.e-13_dp, nfail(1), 'gradient stencil matches its symbol')
    call checkval(errl, 0._dp, 1.e-12_dp, nfail(2), 'Laplacian stencil matches its symbol')
    ! halving k dx reduces the error of the symbols by 2^order
    theta = 0.2_dp
    ratio = (deriv_symbol(order, theta) - theta)/(deriv_symbol(order, 0.5_dp*theta) - 0.5_dp*theta)
    call checkval(ratio, 2._dp**(order + 1), 0.02_dp*2._dp**(order + 1), nfail(3), 'order of the gradient')
    ratio = (laplacian_symbol(order, theta) + theta**2)/(laplacian_symbol(order, 0.5_dp*theta) + 0.25_dp*theta**2)
    call checkval(ratio, 2._dp**(order + 2), 0.02_dp*2._dp**(order + 2), nfail(4), 'order of the Laplacian')
 enddo
 call update_test_scores(ntests, nfail, npass)

end subroutine test_stencils

!-----------------------------------------------------------------------
!+
!  Stencils on an isolated mesh: each transposed operator is the
!  transpose of the operator, and the derivatives of 1/r, for which
!  the fall-off beyond the mesh is exact, converge at fourth order up
!  to the last node
!+
!-----------------------------------------------------------------------
subroutine test_isolated_stencils(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n0 = 20
 type(mesh_t) :: mesh
 real(dp), allocatable :: f(:,:,:), w(:,:,:), df(:,:,:), dw(:,:,:)
 real(dp) :: err(4,2), errt, x(3), r, exact(4)
 integer  :: nfail(3), ires, n, i, j, k, iop

 nfail = 0
 err = 0._dp
 do ires = 1, 2
    n = n0*ires
    mesh = mesh_t(n=n, order=4, dx=10._dp/n, xmin=(/-4.6_dp, -5.1_dp, -4.9_dp/), periodic=.false., &
                  centre=(/0.13_dp, -0.07_dp, 0.21_dp/))
    allocate(f(n,n,n), w(n,n,n), df(n,n,n), dw(n,n,n))
    ! transposes, on random fields
    call random_number(f)
    call random_number(w)
    f = 2._dp*f - 1._dp
    do iop = 1, 4
       call isolated_operator(mesh, iop, .false., f, df)
       call isolated_operator(mesh, iop, .true., w, dw)
       errt = abs(sum(w*df) - sum(dw*f))/sum(abs(w*df))
       call checkval(errt, 0._dp, 1.e-13_dp, nfail(1), 'transposed stencil on an isolated mesh')
    enddo
    ! derivatives of 1/r away from the centre
    do k = 1, n
       do j = 1, n
          do i = 1, n
             x = mesh%xmin + (/i - 1, j - 1, k - 1/)*mesh%dx - mesh%centre
             f(i,j,k) = 1._dp/norm2(x)
          enddo
       enddo
    enddo
    do iop = 1, 4
       call isolated_operator(mesh, iop, .false., f, df)
       do k = 1, n
          do j = 1, n
             do i = 1, n
                x = mesh%xmin + (/i - 1, j - 1, k - 1/)*mesh%dx - mesh%centre
                r = norm2(x)
                if (r < 3._dp) cycle
                exact = (/-x(1)/r**3, 0._dp, 3._dp*x(1)*x(2)/r**5, (3._dp*x(3)**2 - r**2)/r**5/)
                err(iop,ires) = max(err(iop,ires), abs(df(i,j,k) - exact(iop)))
             enddo
          enddo
       enddo
    enddo
    deallocate(f, w, df, dw)
 enddo
 print '(a,4es10.2)', '     isolated mesh, errors of d_x, Laplacian, d_x d_y, d_z d_z of 1/r: ', err(:,2)
 do iop = 1, 4
    call checkval(err(iop,1)/err(iop,2), 16._dp, 4._dp, nfail(2), 'fourth-order stencils up to the edge of an isolated mesh')
 enddo
 call checkval(maxval(err(:,2)), 0._dp, 5.e-5_dp, nfail(3), 'derivatives of 1/r on an isolated mesh')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_isolated_stencils

!-----------------------------------------------------------------------
!+
!  Operator iop of test_isolated_stencils (d_x, Laplacian, d_x d_y,
!  d_z d_z) or its transpose applied to f
!+
!-----------------------------------------------------------------------
subroutine isolated_operator(mesh, iop, transpose, f, df)
 type(mesh_t), intent(in)  :: mesh
 integer,      intent(in)  :: iop
 logical,      intent(in)  :: transpose
 real(dp),     intent(in)  :: f(:,:,:)
 real(dp),     intent(out) :: df(:,:,:)

 select case(iop)
 case(1)
    call mesh_gradient(mesh, f, 1, df, 1._dp, transpose)
 case(2)
    call mesh_laplacian(mesh, f, df, 1._dp, transpose)
 case(3)
    call mesh_second(mesh, f, 1, 2, df, 1._dp, transpose)
 case default
    call mesh_second(mesh, f, 3, 3, df, 1._dp, transpose)
 end select

end subroutine isolated_operator

!-----------------------------------------------------------------------
!+
!  Stencils on nested patches: a mesh of one patch gives the operators
!  of the isolated mesh; on three levels each transposed operator is
!  the transpose of the operator, and the derivatives of 1/r at the
!  nodes that are not covered converge at fourth order
!+
!-----------------------------------------------------------------------
subroutine test_patch_stencils(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n0 = 16, nlev = 3
 type(mesh_t) :: mesh, single
 real(dp), allocatable :: f(:,:,:), w(:,:,:), df(:,:,:), dw(:,:,:)
 real(dp) :: err(4,2), errt, x(3), r, exact(4)
 integer  :: nfail(4), ires, n, i, j, k, iop, level(nlev), lo(3,nlev), l

 nfail = 0
 err = 0._dp
 ! one patch against the isolated mesh
 n = n0
 single = mesh_t(n=n, order=4, dx=16._dp/n, xmin=(/-7.6_dp, -8.1_dp, -7.9_dp/), periodic=.false., &
                 centre=(/0.13_dp, -0.07_dp, 0.21_dp/))
 mesh = single
 call mesh_set_patches(mesh, (/0/), reshape((/0, 0, 0/), (/3, 1/)))
 allocate(f(n,n,n), w(n,n,n), df(n,n,n), dw(n,n,n))
 call random_number(f)
 do iop = 1, 4
    call isolated_operator(single, iop, .false., f, df)
    call isolated_operator(mesh, iop, .false., f, dw)
    call checkval(maxval(abs(dw - df)), 0._dp, 1.e-12_dp, nfail(1), 'one patch gives the isolated stencil')
    call isolated_operator(single, iop, .true., f, df)
    call isolated_operator(mesh, iop, .true., f, dw)
    call checkval(maxval(abs(dw - df)), 0._dp, 1.e-12_dp, nfail(1), 'one patch gives the transposed isolated stencil')
 enddo
 deallocate(f, w, df, dw)
 ! three levels, each covering the middle half of the one below
 do ires = 1, 2
    n = n0*ires
    mesh = mesh_t(n=n, order=4, dx=16._dp/n, xmin=(/-7.6_dp, -8.1_dp, -7.9_dp/), periodic=.false., &
                  centre=(/0.13_dp, -0.07_dp, 0.21_dp/))
    lo(:,1) = 0
    do l = 2, nlev
       lo(:,l) = 2*(lo(:,l-1) + n/4)
    enddo
    level = (/(l - 1, l = 1, nlev)/)
    call mesh_set_patches(mesh, level, lo)
    allocate(f(n,n,n*nlev), w(n,n,n*nlev), df(n,n,n*nlev), dw(n,n,n*nlev))
    call random_number(f)
    call random_number(w)
    f = 2._dp*f - 1._dp
    do iop = 1, 4
       call isolated_operator(mesh, iop, .false., f, df)
       call isolated_operator(mesh, iop, .true., w, dw)
       errt = abs(sum(w*df) - sum(dw*f))/sum(abs(w*df))
       call checkval(errt, 0._dp, 1.e-13_dp, nfail(2), 'transposed stencil on nested patches')
    enddo
    do k = 1, n*nlev
       do j = 1, n
          do i = 1, n
             f(i,j,k) = 1._dp/norm2(mesh_node(mesh, i, j, k) - mesh%centre)
          enddo
       enddo
    enddo
    do iop = 1, 4
       call isolated_operator(mesh, iop, .false., f, df)
       do k = 1, n*nlev
          do j = 1, n
             do i = 1, n
                x = mesh_node(mesh, i, j, k) - mesh%centre
                r = norm2(x)
                if (r < 1.2_dp .or. mesh_weight(mesh, i, j, k) == 0._dp) cycle
                exact = (/-x(1)/r**3, 0._dp, 3._dp*x(1)*x(2)/r**5, (3._dp*x(3)**2 - r**2)/r**5/)
                err(iop,ires) = max(err(iop,ires), abs(df(i,j,k) - exact(iop)))
             enddo
          enddo
       enddo
    enddo
    deallocate(f, w, df, dw)
 enddo
 print '(a,4es10.2)', '     nested patches, errors of d_x, Laplacian, d_x d_y, d_z d_z of 1/r: ', err(:,2)
 print '(a,4f8.2)', '     ratios of the errors at half the resolution: ', err(:,1)/err(:,2)
 do iop = 1, 4
    call checkval(err(iop,1)/err(iop,2), 16._dp, 8._dp, nfail(3), 'fourth-order stencils on nested patches')
 enddo
 call checkval(maxval(err(:,2)), 0._dp, 2.e-3_dp, nfail(4), 'derivatives of 1/r on nested patches')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_patch_stencils

!-----------------------------------------------------------------------
!+
!  The projector is idempotent and its output is trace-free and
!  divergence-free under the mesh gradient, to round-off; it removes a
!  pure-gauge field and preserves a transverse-traceless wave
!+
!-----------------------------------------------------------------------
subroutine test_projector(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 type(mesh_t) :: mesh
 real(dp), allocatable :: s(:,:,:,:), s2(:,:,:,:), xi(:,:,:,:), d(:,:,:), div(:,:,:)
 real(dp) :: scale, errdiv
 integer  :: nfail(5), order, i, j

 nfail = 0
 allocate(s(n,n,n,6), s2(n,n,n,6), xi(n,n,n,6), d(n,n,n), div(n,n,n))
 do order = 2, 6, 2
    mesh = mesh_t(n=n, order=order, dx=0.7_dp)
    call random_field(s)
    call tt_project(mesh, s)
    scale = maxval(abs(s))
    s2 = s
    call tt_project(mesh, s2)
    call checkval(maxval(abs(s2 - s))/scale, 0._dp, 1.e-13_dp, nfail(1), 'projector is idempotent')
    call checkval(maxval(abs(s(:,:,:,1) + s(:,:,:,4) + s(:,:,:,6)))/scale, 0._dp, 1.e-13_dp, &
                  nfail(2), 'projected field is trace-free')
    errdiv = 0._dp
    do i = 1, 3
       div = 0._dp
       do j = 1, 3
          call mesh_gradient(mesh, s(:,:,:,ipack(i,j)), j, d)
          div = div + d
       enddo
       errdiv = max(errdiv, maxval(abs(div))*mesh%dx/scale)
    enddo
    call checkval(errdiv, 0._dp, 1.e-13_dp, nfail(3), 'projected field is transverse')

    ! pure gauge: s_ij = d_i xi_j + d_j xi_i
    call random_field(xi)
    do i = 1, 3
       do j = i, 3
          call mesh_gradient(mesh, xi(:,:,:,j), i, d)
          call mesh_gradient(mesh, xi(:,:,:,i), j, div)
          s(:,:,:,ipack(i,j)) = d + div
       enddo
    enddo
    scale = maxval(abs(s))
    call tt_project(mesh, s)
    call checkval(maxval(abs(s))/scale, 0._dp, 1.e-13_dp, nfail(4), 'pure-gauge field is removed')

    ! plus-polarised wave along z
    s = 0._dp
    do i = 1, n
       s(:,:,i,1) = cos(twopi*2*(i-1)/n)
       s(:,:,i,4) = -s(:,:,i,1)
    enddo
    s2 = s
    call tt_project(mesh, s2)
    call checkval(maxval(abs(s2 - s)), 0._dp, 1.e-13_dp, nfail(5), 'transverse-traceless wave is preserved')
 enddo
 call update_test_scores(ntests, nfail, npass)
 deallocate(s, s2, xi, d, div)

end subroutine test_projector

!-----------------------------------------------------------------------
!+
!  The Poisson solver inverts the mesh Laplacian
!+
!-----------------------------------------------------------------------
subroutine test_poisson(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 type(mesh_t) :: mesh
 real(dp), allocatable :: f(:,:,:,:), u(:,:,:), lap(:,:,:)
 integer :: nfail(2), order

 nfail = 0
 allocate(f(n,n,n,1), u(n,n,n), lap(n,n,n))
 call random_field(f)
 f = f - sum(f)/n**3
 do order = 2, 6, 2
    mesh = mesh_t(n=n, order=order, dx=0.7_dp)
    call poisson_periodic(mesh, f(:,:,:,1), u)
    call mesh_laplacian(mesh, u, lap)
    call checkval(maxval(abs(lap - f(:,:,:,1))), 0._dp, 1.e-12_dp, nfail(1), 'Laplacian of the Poisson solution')
    call checkval(sum(u)/n**3, 0._dp, 1.e-14_dp, nfail(2), 'solution has zero mean')
 enddo
 call update_test_scores(ntests, nfail, npass)
 deallocate(f, u, lap)

end subroutine test_poisson

!-----------------------------------------------------------------------
!+
!  Deposition conserves the deposited quantity, interpolation is its
!  adjoint, and the interpolated gradient is the derivative of the
!  interpolated value
!+
!-----------------------------------------------------------------------
subroutine test_transfer(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 8
 real(dp), parameter :: eps = 1.e-5_dp
 type(mesh_t) :: mesh
 real(dp), allocatable :: f(:,:,:,:), rho(:,:,:,:)
 real(dp) :: x(3), y(3), q(2), fx(2), dfx(3,2), fp(2), fm(2), dum(3,2), err
 integer  :: nfail(3), i

 nfail = 0
 mesh = mesh_t(n=n, order=4, dx=0.5_dp, xmin=(/-1._dp, 0.3_dp, 2._dp/))
 allocate(f(n,n,n,2), rho(n,n,n,2))
 call random_field(f)
 x = (/-1.13_dp, 4.71_dp, 2.26_dp/)   ! stencil wraps around the box in x and y
 q = (/1.7_dp, -0.4_dp/)
 rho = 0._dp
 call deposit(mesh, x, 2, q, rho)
 call checkval(sum(rho(:,:,:,1))*mesh%dx**3, q(1), 1.e-14_dp, nfail(1), 'deposited total')
 call interpolate(mesh, x, 2, f, fx, dfx)
 call checkval(sum(rho*f)*mesh%dx**3, dot_product(q, fx), 1.e-14_dp, nfail(2), &
               'interpolation is the adjoint of deposition')
 err = 0._dp
 do i = 1, 3
    y = x; y(i) = x(i) + eps
    call interpolate(mesh, y, 2, f, fp, dum)
    y(i) = x(i) - eps
    call interpolate(mesh, y, 2, f, fm, dum)
    err = max(err, maxval(abs((fp - fm)/(2._dp*eps) - dfx(i,:))))
 enddo
 call checkval(err, 0._dp, 1.e-9_dp, nfail(3), 'interpolated gradient')
 call update_test_scores(ntests, nfail, npass)
 deallocate(f, rho)

end subroutine test_transfer

!-----------------------------------------------------------------------
!+
!  Particles on nested patches: the dual operations are the transposes
!  of the density and of the average, the average of a linear field is
!  its value at the particle, and the gradients are the derivatives
!+
!-----------------------------------------------------------------------
subroutine test_patch_transfer(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16, nlev = 3
 real(dp), parameter :: eps = 1.e-5_dp
 ! one particle averaged on the root and one on the level above it, each
 ! one spacing wide there
 real(dp), parameter :: xp(3,2) = reshape((/1.913_dp, 0.307_dp, -0.411_dp, 0.213_dp, 0.109_dp, -0.317_dp/), (/3, 2/))
 real(dp), parameter :: width(2) = (/1._dp, 0.5_dp/)
 type(mesh_t) :: mesh
 real(dp), allocatable :: f(:,:,:,:), rho(:,:,:,:)
 real(dp) :: x(3), y(3), q(2), fx(2), dfx(3,2), fp(2), fm(2), dum(3,2), err, sigma
 integer  :: nfail(4), i, j, k, l, ip, idual, level(nlev), lo(3,nlev)
 logical  :: dual

 nfail = 0
 mesh = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-7.6_dp, -8.1_dp, -7.9_dp/), periodic=.false.)
 lo(:,1) = 0
 do l = 2, nlev
    lo(:,l) = 2*(lo(:,l-1) + n/4)
 enddo
 level = (/(l - 1, l = 1, nlev)/)
 call mesh_set_patches(mesh, level, lo)
 allocate(f(n,n,n*nlev,2), rho(n,n,n*nlev,2))
 q = (/1.7_dp, -0.4_dp/)
 do ip = 1, 2
    x = xp(:,ip)
    sigma = width(ip)
    call random_number(f)
    do idual = 0, 1
       dual = idual == 1
       rho = 0._dp
       call deposit(mesh, x, 2, q, rho, sigma, dual)
       call interpolate(mesh, x, 2, f, fx, dfx, sigma, .not.dual)
       call checkval(sum(rho*f)*mesh%dx**3, dot_product(q, fx), 1.e-13_dp, nfail(1), &
                     'transposes of the density and the average on nested patches')
       err = 0._dp
       do i = 1, 3
          y = x; y(i) = x(i) + eps
          call interpolate(mesh, y, 2, f, fp, dum, sigma, .not.dual)
          y(i) = x(i) - eps
          call interpolate(mesh, y, 2, f, fm, dum, sigma, .not.dual)
          err = max(err, maxval(abs((fp - fm)/(2._dp*eps) - dfx(i,:))))
       enddo
       call checkval(err, 0._dp, 1.e-8_dp, nfail(2), 'interpolated gradient on nested patches')
    enddo
    ! a linear field
    do k = 1, n*nlev
       do j = 1, n
          do i = 1, n
             f(i,j,k,1) = 0.3_dp + dot_product((/0.7_dp, -0.2_dp, 0.5_dp/), mesh_node(mesh, i, j, k))
          enddo
       enddo
    enddo
    call interpolate(mesh, x, 1, f(:,:,:,1:1), fx(1:1), dfx(:,1:1), sigma)
    call checkval(fx(1), 0.3_dp + dot_product((/0.7_dp, -0.2_dp, 0.5_dp/), x), 1.e-6_dp, nfail(3), &
                  'average of a linear field on nested patches')
    call checkval(dfx(1,1), 0.7_dp, 5.e-5_dp, nfail(4), 'gradient of the average of a linear field')
 enddo
 call update_test_scores(ntests, nfail, npass)
 deallocate(f, rho)

end subroutine test_patch_transfer

!-----------------------------------------------------------------------
!+
!  Standing transverse-traceless wave: the leapfrog solution follows
!  the discrete dispersion relation cos(w dt) = 1 + lambda dt^2/2 with
!  lambda the symbol of the Laplacian, the energy stays bounded, and the
!  frequency converges to the continuum value at the order of the
!  stencil; the static solver gives a field in equilibrium
!+
!-----------------------------------------------------------------------
subroutine test_free_wave(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16, nsteps = 200
 real(dp), parameter :: amp = 1.e-3_dp, pi_ = 0.5_dp*twopi
 type(mesh_t) :: mesh
 real(dp), allocatable :: h(:,:,:,:), pim(:,:,:,:), src(:,:,:,:), h0(:,:,:,:)
 real(dp) :: dt, theta, lambda, omega, e0, e1, err(2), wk
 integer  :: nfail(4), order, i, istep, ires

 nfail = 0
 allocate(h(n,n,n,6), pim(n,n,n,6), src(n,n,n,6), h0(n,n,n,6))
 src = 0._dp
 theta = twopi*2/n
 do order = 2, 6, 2
    mesh = mesh_t(n=n, order=order, dx=0.25_dp)
    dt = 0.4_dp*mesh%dx
    h0 = 0._dp
    do i = 1, n
       h0(:,:,i,1) = amp*cos(theta*(i-1))
       h0(:,:,i,4) = -h0(:,:,i,1)
    enddo
    h   = h0
    pim = 0._dp
    e0  = tt_field_energy(mesh, h, pim)
    do istep = 1, nsteps
       call tt_field_kick(mesh, h, src, 0.5_dp*dt, pim)
       call tt_field_drift(pim, dt, h)
       call tt_field_kick(mesh, h, src, 0.5_dp*dt, pim)
    enddo
    e1 = tt_field_energy(mesh, h, pim)
    lambda = laplacian_symbol(order, theta)/mesh%dx**2
    omega  = acos(1._dp + 0.5_dp*lambda*dt**2)/dt
    call checkval(maxval(abs(h - cos(omega*nsteps*dt)*h0))/amp, 0._dp, 1.e-11_dp, nfail(1), &
                  'wave follows the discrete dispersion relation')
    ! leapfrog conserves a modified energy that differs by (w dt)^2/4
    call checkval(e1/e0, 1._dp, -0.25_dp*lambda*dt**2, nfail(2), 'wave energy within the leapfrog bound')
    ! error of the frequency of the semi-discrete scheme at two resolutions
    do ires = 1, 2
       wk = 0.2_dp/ires
       err(ires) = sqrt(-laplacian_symbol(order, wk))/wk - 1._dp
    enddo
    call checkval(err(1)/err(2), 2._dp**order, 0.02_dp*2._dp**order, nfail(3), 'order of the phase velocity')
 enddo

 ! equilibrium with a static source: one kick leaves the momentum unchanged
 call random_field(src)
 call tt_project(mesh, src)
 call tt_field_static(mesh, src, h)
 pim = 0._dp
 call tt_field_kick(mesh, h, src, 1._dp, pim)
 call checkval(maxval(abs(pim))/maxval(abs(src)), 0._dp, 1.e-13_dp, nfail(4), 'static field is in equilibrium')
 call update_test_scores(ntests, nfail, npass)
 deallocate(h, pim, src, h0)

end subroutine test_free_wave

end module test_ttfield
