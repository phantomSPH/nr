!--------------------------------------------------------------------------!
! NR code — unit tests of the full reduced Hamiltonian in the ADM-TT gauge
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_admtt
!
! Tests of the constraint kernel, the elliptic solves, the exactness of
! the forces and the time integration of the full nonlinear system.
!
! :References: notes D1, D2 (nrsph repository, docs/)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, tt_projection, tt_field, admtt_c,
!   hamiltonian_admtt, step_admtt, test_ttfield, testutils
!
 use kinds,             only: dp
 use mesh_fd,           only: mesh_t, deriv_symbol, mesh_set_patches, mesh_nk, mesh_node
 use tt_projection,     only: tt_project, tensor_dot, ipack, tensor_divergence
 use tt_field,          only: tt_field_energy
 use admtt_c,           only: admtt_constraints, admtt_jacobian, ninput
 use hamiltonian_admtt, only: admtt_t, admtt_init, admtt_solve, admtt_energy, admtt_derivs, admtt_bowen_york, &
                              admtt_project => project, &
                              admtt_residual, admtt_transpose, admtt_linearised, admtt_set_jacobian, &
                              admtt_hole_residual, admtt_field_momentum
 use step_admtt,        only: admtt_step, admtt_relax, admtt_float, admtt_evaluate, admtt_set_velocity, rates_t
 use puncture_fields,   only: hole_tables_t, hole_tables, hole_momentum_field, radial_derivs, &
                              trumpet_areal_radius, trumpet_conformal, trumpet_kappa, &
                              trumpet_momentum_field, trumpet_full_momentum
 use test_ttfield,      only: random_field
 use testutils,         only: checkval, update_test_scores
 implicit none

 public :: test_admtt_all, test_isolated, test_patches, test_projection

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all tests of the full scheme
!+
!-----------------------------------------------------------------------
subroutine test_admtt_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 write(*,'(/,a)') '--> testing the full reduced Hamiltonian (ADM-TT)'
 call test_kernel(ntests, npass)
 call test_transpose(ntests, npass)
 call test_static(ntests, npass)
 call test_linear_limit(ntests, npass)
 call test_forces(ntests, npass)
 call test_field_momentum(ntests, npass)
 call test_evolution(ntests, npass)
 call test_floating_mesh(ntests, npass)
 call test_particle_at_rest(ntests, npass)
 call test_self_force(ntests, npass)
 call test_hole_field(ntests, npass)
 call test_trumpet_profile(ntests, npass)
 call test_holes(ntests, npass)
 call test_trumpets(ntests, npass, .false.)
 call test_trumpets(ntests, npass, .true.)
 call test_trumpet_lattice(ntests, npass)
 call test_set_velocity(ntests, npass)
 call test_relax(ntests, npass)
 call test_isolated(ntests, npass)
 call test_patches(ntests, npass)
 call test_projection(ntests, npass)

end subroutine test_admtt_all

!-----------------------------------------------------------------------
!+
!  A state with two moving particles and a small random field, on a
!  mesh of n points per dimension with box size 16
!+
!-----------------------------------------------------------------------
subroutine setup_binary(n, amp, st)
 integer,       intent(in)  :: n
 real(dp),      intent(in)  :: amp
 type(admtt_t), intent(out) :: st
 type(mesh_t) :: mesh

 mesh = mesh_t(n=n, order=4, dx=16._dp/n, xmin=(/-8._dp, -8._dp, -8._dp/))
 call admtt_init(st, mesh, 2)
 st%m = (/0.5_dp, 0.3_dp/)
 st%x(:,1) = (/-2.13_dp, 0.31_dp, 0.17_dp/)
 st%x(:,2) = (/ 2.41_dp, -0.22_dp, -0.4_dp/)
 st%p(:,1) = (/ 0.02_dp, 0.11_dp, -0.03_dp/)
 st%p(:,2) = (/-0.01_dp, -0.09_dp, 0.04_dp/)
 call random_field(st%h)
 st%pim = cshift(st%h, 3, 1)
 st%h   = amp*st%h
 st%pim = amp*st%pim/(32._dp*3.14159_dp)
 call tt_project(st%mesh, st%h)
 call tt_project(st%mesh, st%pim)

end subroutine setup_binary

!-----------------------------------------------------------------------
!+
!  Momentum and angular momentum of the particles (pp, jp) and of the
!  particles and the field together (pt, jt)
!+
!-----------------------------------------------------------------------
subroutine momenta(st, pp, jp, pt, jt)
 type(admtt_t), intent(in)  :: st
 real(dp),      intent(out) :: pp(3), jp(3), pt(3), jt(3)
 real(dp) :: pf(3), jf(3)
 integer  :: a

 pp = sum(st%p, dim=2)
 jp = 0._dp
 do a = 1, st%nb
    jp = jp + (/st%x(2,a)*st%p(3,a) - st%x(3,a)*st%p(2,a), st%x(3,a)*st%p(1,a) - st%x(1,a)*st%p(3,a), &
                st%x(1,a)*st%p(2,a) - st%x(2,a)*st%p(1,a)/)
 enddo
 call admtt_field_momentum(st, pf, jf)
 pt = pp + pf
 jt = jp + jf

end subroutine momenta

!-----------------------------------------------------------------------
!+
!  The kernel's Jacobian agrees with differences of its constraints
!+
!-----------------------------------------------------------------------
subroutine test_kernel(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp), parameter :: eps = 1.e-5_dp
 real(dp) :: z(ninput), zp(ninput), jac(4,ninput), cp(4), cm(4), errmax
 integer  :: nfail(1), i

 call random_number(z)
 z = 0.2_dp*(z - 0.5_dp)
 z((/1, 4, 6/)) = z((/1, 4, 6/)) + 1.3_dp
 call admtt_jacobian(z(1:6), z(7:24), z(25:60), z(61:63), z(64:69), jac)
 errmax = 0._dp
 do i = 1, ninput
    zp = z; zp(i) = z(i) + eps
    call admtt_constraints(zp(1:6), zp(7:24), zp(25:60), zp(61:63), zp(64:69), cp)
    zp(i) = z(i) - eps
    call admtt_constraints(zp(1:6), zp(7:24), zp(25:60), zp(61:63), zp(64:69), cm)
    errmax = max(errmax, maxval(abs(jac(:,i) - (cp - cm)/(2._dp*eps))))
 enddo
 nfail = 0
 call checkval(errmax, 0._dp, 1.e-8_dp, nfail(1), 'kernel Jacobian vs differences')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_kernel

!-----------------------------------------------------------------------
!+
!  Errors of the linearised constraints against differences of the
!  constraints (errlin) and of the transpose identity (errtr), for
!  random changes of the unknowns about the state st with the fields
!  psi and V replaced by random ones
!+
!-----------------------------------------------------------------------
subroutine check_linearisation(st, errlin, errtr)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(out)   :: errlin, errtr
 real(dp), parameter :: eps = 1.e-5_dp
 real(dp), allocatable :: du(:,:,:,:), lam(:,:,:,:), cp(:,:,:,:), cm(:,:,:,:), grad(:,:,:,:), &
                          gh(:,:,:,:), gpi(:,:,:,:), rnd(:,:,:,:), psi0(:,:,:), v0(:,:,:,:)
 real(dp) :: da(st%nb), mu(st%nb), alpha0(st%nb), hp(st%nb), hm(st%nb), dc(st%nb), galpha(st%nb)
 real(dp) :: lhs, rhs
 integer  :: n, nk, ic

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 allocate(du(n,n,nk,4), lam(n,n,nk,4), cp(n,n,nk,4), cm(n,n,nk,4), grad(n,n,nk,4), gh(n,n,nk,6), &
          gpi(n,n,nk,6), rnd(n,n,nk,6), psi0(n,n,nk), v0(n,n,nk,3))
 call random_field(rnd)
 du  = rnd(:,:,:,1:4)
 lam = cshift(rnd(:,:,:,2:5), 2, 2)
 ! the multipliers vanish at nodes covered by a finer patch
 if (allocated(st%mesh%vol)) then
    do ic = 1, 4
       where (st%mesh%vol == 0._dp) lam(:,:,:,ic) = 0._dp
    enddo
 endif
 st%psi = 0.1_dp*rnd(:,:,:,6)
 st%v   = 0.01_dp*cshift(rnd(:,:,:,3:5), 3, 3)
 call random_number(da)
 call random_number(mu)
 where (.not.st%hole) da = 0._dp
 where (st%hole .and. st%alpha <= 0._dp) st%alpha = st%m
 psi0 = st%psi
 v0   = st%v
 alpha0 = st%alpha

 st%psi = psi0 + eps*du(:,:,:,1); st%v = v0 + eps*du(:,:,:,2:4); st%alpha = alpha0 + eps*da
 call admtt_residual(st, cp)
 call admtt_hole_residual(st, hp)
 st%psi = psi0 - eps*du(:,:,:,1); st%v = v0 - eps*du(:,:,:,2:4); st%alpha = alpha0 - eps*da
 call admtt_residual(st, cm)
 call admtt_hole_residual(st, hm)
 st%psi = psi0; st%v = v0; st%alpha = alpha0
 call admtt_residual(st, gh(:,:,:,1:4))      ! leaves the metric of the base state in st
 call admtt_hole_residual(st, dc)
 call admtt_set_jacobian(st)
 cp = (cp - cm)/(2._dp*eps)
 hp = (hp - hm)/(2._dp*eps)
 call admtt_linearised(st, du(:,:,:,1), du(:,:,:,2:4), da, cm, dc)
 errlin = max(maxval(abs(cm - cp))/maxval(abs(cp)), maxval(abs(dc - hp)))
 call admtt_transpose(st, lam, mu, grad(:,:,:,1), grad(:,:,:,2:4), gh, gpi, galpha)
 lhs = sum(lam*cm) + sum(mu*dc)
 rhs = sum(grad*du) + sum(galpha*da)
 errtr = abs(lhs - rhs)/abs(rhs)

end subroutine check_linearisation

!-----------------------------------------------------------------------
!+
!  The linearised constraints agree with differences of the constraints,
!  and the map from lapse and shift to the derivatives with respect to
!  (psi, V) is their transpose, for cloud particles and for holes with
!  momentum
!+
!-----------------------------------------------------------------------
subroutine test_transpose(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 12
 type(admtt_t) :: st
 type(mesh_t)  :: mesh
 real(dp) :: errlin, errtr
 integer  :: nfail(4)

 nfail = 0
 call setup_binary(n, 1.e-2_dp, st)
 call check_linearisation(st, errlin, errtr)
 call checkval(errlin, 0._dp, 1.e-7_dp, nfail(1), 'linearised constraints vs differences')
 call checkval(errtr, 0._dp, 1.e-12_dp, nfail(2), 'transpose of the constraint Jacobian')

 ! the same state with the particles carried as holes
 mesh = st%mesh
 mesh%sigma = 1.5_dp
 call setup_binary(n, 1.e-2_dp, st)
 st%mesh = mesh
 st%hole = .true.
 call check_linearisation(st, errlin, errtr)
 call checkval(errlin, 0._dp, 1.e-7_dp, nfail(3), 'linearised constraints vs differences (holes)')
 call checkval(errtr, 0._dp, 1.e-12_dp, nfail(4), 'transpose of the constraint Jacobian (holes)')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_transpose

!-----------------------------------------------------------------------
!+
!  Particles at rest: the solves converge, the binding energy of a
!  particle scales as its mass squared and, away from the particle, the
!  weak-field lapse is 1 - 2 psi
!+
!-----------------------------------------------------------------------
subroutine test_static(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 real(dp) :: mass(2), bind(2), ratio
 integer  :: nfail(4), ierr, i

 mesh  = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-8._dp, -8._dp, -8._dp/))
 mass  = (/0.02_dp, 0.04_dp/)
 nfail = 0
 do i = 1, 2
    call admtt_init(st, mesh, 1)
    st%m = mass(i)
    st%x(:,1) = (/0.2_dp, -0.3_dp, 0.1_dp/)
    call admtt_solve(st, ierr)
    bind(i) = mass(i) - admtt_energy(st)
 enddo
 ratio = (1._dp - st%lam(13,9,9,1))/(2._dp*st%psi(13,9,9))   ! four cells from the particle
 call checkval(ierr, 0, 0, nfail(1), 'elliptic solves converge')
 call checkval(bind(1) > 0._dp, .true., nfail(2), 'energy below the rest mass')
 call checkval(bind(2)/bind(1), 4._dp, 0.1_dp, nfail(3), 'binding energy proportional to m^2')
 call checkval(ratio, 1._dp, 0.15_dp, nfail(4), 'weak-field lapse = 1 - 2 psi')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_static

!-----------------------------------------------------------------------
!+
!  For a weak field in vacuum the Hamiltonian is the energy of the
!  linear field
!+
!-----------------------------------------------------------------------
subroutine test_linear_limit(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 real(dp) :: energy, elin, x(3), env
 integer  :: nfail(2), ierr, i, j, k, ic

 mesh = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-8._dp, -8._dp, -8._dp/))
 call admtt_init(st, mesh, 0)
 ! a smooth packet well inside the box, different in each component
 do k = 1, n
    do j = 1, n
       do i = 1, n
          x   = mesh%xmin + (/i - 1, j - 1, k - 1/)*mesh%dx + 0.5_dp
          env = 1.e-3_dp*exp(-dot_product(x, x)/(2._dp*2._dp**2))
          do ic = 1, 6
             st%h(i,j,k,ic)   = env*cos(0.3_dp*ic + 0.5_dp*x(1 + mod(ic, 3)))
             st%pim(i,j,k,ic) = 0.01_dp*env*sin(0.7_dp*ic + 0.4_dp*x(1 + mod(ic + 1, 3)))
          enddo
       enddo
    enddo
 enddo
 call tt_project(st%mesh, st%h)
 call tt_project(st%mesh, st%pim)
 call admtt_solve(st, ierr)
 energy = admtt_energy(st)
 elin   = tt_field_energy(mesh, st%h, st%pim)
 nfail  = 0
 call checkval(ierr, 0, 0, nfail(1), 'elliptic solves converge')
 call checkval(energy/elin, 1._dp, 0.05_dp, nfail(2), 'energy of a weak field / linear theory')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_linear_limit

!-----------------------------------------------------------------------
!+
!  Energy of the state after shifting one particle coordinate or
!  momentum component, or the fields along given directions, by eps
!+
!-----------------------------------------------------------------------
function shifted_energy(st0, ivar, a, i, dh, dpim, eps) result(energy)
 type(admtt_t), intent(in) :: st0
 integer,       intent(in) :: ivar, a, i
 real(dp),      intent(in) :: dh(:,:,:,:), dpim(:,:,:,:), eps
 type(admtt_t) :: st
 real(dp) :: energy
 integer  :: ierr

 st = st0
 select case(ivar)
 case(1)
    st%x(i,a) = st%x(i,a) + eps
 case(2)
    st%p(i,a) = st%p(i,a) + eps
 case(3)
    st%h = st%h + eps*dh
 case default
    st%pim = st%pim + eps*dpim
 end select
 call admtt_solve(st, ierr)
 energy = admtt_energy(st)

end function shifted_energy

!-----------------------------------------------------------------------
!+
!  Hamilton's equations from the lapse and shift agree with differences
!  of the Hamiltonian, for the particles and for the field
!+
!-----------------------------------------------------------------------
subroutine test_forces(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 12
 type(admtt_t) :: st
 real(dp), allocatable :: dhdt(:,:,:,:), dpimdt(:,:,:,:), dh(:,:,:,:), dpim(:,:,:,:)
 real(dp) :: dxdt(3,2), dpdt(3,2), fd, dv, epsx, epsf, errx, errp
 integer  :: nfail(5), ierr, a, i

 call setup_binary(n, 1.e-2_dp, st)
 st%tol = 1.e-13_dp      ! differences of the energy need tight solves
 allocate(dhdt(n,n,n,6), dpimdt(n,n,n,6), dh(n,n,n,6), dpim(n,n,n,6))
 call admtt_solve(st, ierr)
 call admtt_derivs(st, dxdt, dpdt, dhdt, dpimdt)
 dv = st%mesh%dx**3
 ! directions for the field derivatives
 call random_field(dh)
 dpim = cshift(dh, 4, 3)
 call tt_project(st%mesh, dh)
 call tt_project(st%mesh, dpim)

 epsx = 3.e-5_dp
 epsf = 1.e-5_dp
 errx = 0._dp
 errp = 0._dp
 do a = 1, 2
    do i = 1, 3
       fd   = (shifted_energy(st, 1, a, i, dh, dpim, epsx) - shifted_energy(st, 1, a, i, dh, dpim, -epsx))/(2._dp*epsx)
       errx = max(errx, abs(fd + dpdt(i,a))/maxval(abs(dpdt)))
       fd   = (shifted_energy(st, 2, a, i, dh, dpim, epsx) - shifted_energy(st, 2, a, i, dh, dpim, -epsx))/(2._dp*epsx)
       errp = max(errp, abs(fd - dxdt(i,a))/maxval(abs(dxdt)))
    enddo
 enddo
 nfail = 0
 call checkval(ierr, 0, 0, nfail(1), 'elliptic solves converge')
 call checkval(errx, 0._dp, 2.e-5_dp, nfail(2), 'dp/dt = -dH/dx')
 call checkval(errp, 0._dp, 2.e-5_dp, nfail(3), 'dx/dt = dH/dp')
 fd = (shifted_energy(st, 3, 1, 1, dh, dpim, epsf) - shifted_energy(st, 3, 1, 1, dh, dpim, -epsf))/(2._dp*epsf)
 call checkval(-dv*tensor_dot(dpimdt, dh), fd, 2.e-5_dp*max(abs(fd), 0.2_dp), nfail(4), 'dpi/dt = -dH/dh')
 fd = (shifted_energy(st, 4, 1, 1, dh, dpim, epsf) - shifted_energy(st, 4, 1, 1, dh, dpim, -epsf))/(2._dp*epsf)
 call checkval(dv*tensor_dot(dhdt, dpim), fd, 2.e-5_dp*max(abs(fd), 0.2_dp), nfail(5), 'dh/dt = dH/dpi')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_forces

!-----------------------------------------------------------------------
!+
!  Momentum and angular momentum of a circularly polarised plane wave
!  travelling along z: P_z = 2 k d A^2 V/(16 pi) with d the derivative
!  symbol of the mesh, and J_z = -2 P_z/d, the spin of a wave whose
!  polarisation pattern turns clockwise about z
!+
!-----------------------------------------------------------------------
subroutine test_field_momentum(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 real(dp), parameter :: amp = 1.e-3_dp, pi = 4._dp*atan(1._dp)
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 real(dp) :: pf(3), jf(3), k, d, z, vol, pz
 integer  :: nfail(3), i

 nfail = 0
 mesh = mesh_t(n=n, order=4, dx=0.5_dp, xmin=(/-4._dp, -4._dp, -4._dp/))
 call admtt_init(st, mesh, 0)
 k   = 2._dp*2._dp*pi/(n*mesh%dx)
 d   = deriv_symbol(mesh%order, k*mesh%dx)/mesh%dx
 vol = (n*mesh%dx)**3
 do i = 1, n
    z = mesh%xmin(3) + (i-1)*mesh%dx
    st%h(:,:,i,1)   =  amp*cos(k*z)
    st%h(:,:,i,4)   = -amp*cos(k*z)
    st%h(:,:,i,2)   =  amp*sin(k*z)
    st%pim(:,:,i,1) =  amp*k*sin(k*z)/(16._dp*pi)
    st%pim(:,:,i,4) = -amp*k*sin(k*z)/(16._dp*pi)
    st%pim(:,:,i,2) = -amp*k*cos(k*z)/(16._dp*pi)
 enddo
 call admtt_field_momentum(st, pf, jf)
 pz = 2._dp*k*d*amp**2*vol/(16._dp*pi)
 call checkval(pf(3), pz, 1.e-8_dp*pz, nfail(1), 'momentum of a plane wave')
 call checkval(abs(pf(1)) + abs(pf(2)), 0._dp, 1.e-8_dp*pz, nfail(2), 'momentum along the wave only')
 call checkval(jf(3), -2._dp*pz/d, 1.e-8_dp*pz/d, nfail(3), 'spin of a circularly polarised wave')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_field_momentum

!-----------------------------------------------------------------------
!+
!  Mesh whose origin follows the particles: the energy changes under a
!  shift of the mesh alone by the net force on the particles, which is
!  what makes the Hamiltonian in the frame of the mesh exactly invariant
!  under translations; an evolution then keeps the total momentum of
!  particles and field to round-off, with the energy error still falling
!  as dt^2 and the integration reversible
!+
!-----------------------------------------------------------------------
subroutine test_floating_mesh(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 12
 real(dp), parameter :: tol = 1.e-11_dp, eps = 1.e-3_dp, dir(3) = (/0.6_dp, -0.64_dp, 0.48_dp/)
 type(admtt_t) :: st, st0
 type(rates_t) :: r
 real(dp) :: e0, ep, em, err(2), dt, drev, ptot0(3), dptot
 integer  :: nfail(5), ierr, ierrmax, level, nsteps, i

 nfail = 0
 call setup_binary(n, 1.e-2_dp, st0)
 ! energy against the position of the mesh, with the particles and the node values fixed
 st = st0
 call admtt_evaluate(st, r, ierr)
 st%mesh%xmin = st0%mesh%xmin + eps*dir
 call admtt_solve(st, ierr)
 ep = admtt_energy(st)
 st%mesh%xmin = st0%mesh%xmin - eps*dir
 call admtt_solve(st, ierr)
 em = admtt_energy(st)
 call checkval((ep - em)/(2._dp*eps), dot_product(sum(r%p, dim=2), dir), 1.e-4_dp, nfail(1), 'dH/d(mesh origin) = net force')

 ! evolution in the frame of the mesh, which follows the centre of mass
 st0%mesh%xmin = (/-8._dp, -8._dp, -8._dp/)
 call admtt_float(st0, st0%m)
 ptot0 = sum(st0%p, dim=2)
 ierrmax = 0
 dptot = 0._dp
 do level = 1, 2
    st = st0
    if (allocated(r%x)) deallocate(r%x, r%p, r%h, r%pim)     ! restart from the initial state
    nsteps = 2*level
    dt = 0.8_dp/nsteps
    do i = 1, nsteps
       call admtt_step(st, dt, tol, 50, r, ierr)
       ierrmax = max(ierrmax, ierr)
       dptot = max(dptot, norm2(sum(st%p, dim=2) - ptot0))
    enddo
    if (level == 1) then
       call admtt_evaluate(st0, r, ierr)
       e0 = admtt_energy(st0)
    endif
    call admtt_evaluate(st, r, ierr)
    err(level) = abs(admtt_energy(st) - e0)
 enddo
 do i = 1, nsteps
    call admtt_step(st, -dt, tol, 50, r, ierr)
 enddo
 drev = max(maxval(abs(st%x - st0%x)), maxval(abs(st%p - st0%p))/maxval(abs(st0%p)), &
            maxval(abs(st%h - st0%h))/maxval(abs(st0%h)))
 call checkval(ierrmax, 0, 0, nfail(2), 'implicit stages converge')
 call checkval(dptot, 0._dp, 1.e-14_dp, nfail(3), 'total momentum to round-off')
 call checkval(err(1)/err(2), 4._dp, 1.2_dp, nfail(4), 'energy error ratio on halving dt')
 call checkval(drev, 0._dp, 1.e-7_dp, nfail(5), 'reversibility')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_floating_mesh

!-----------------------------------------------------------------------
!+
!  Evolution of two particles and the field: the energy error falls as
!  dt^2 and the integration is reversible
!+
!-----------------------------------------------------------------------
subroutine test_evolution(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 12
 real(dp), parameter :: tol = 1.e-11_dp
 type(admtt_t) :: st, st0
 type(rates_t) :: r
 real(dp) :: e0, err(2), dt, drev
 real(dp) :: pp0(3), jp0(3), pt0(3), jt0(3), pp(3), jp(3), pt(3), jt(3)
 integer  :: nfail(3), ierr, ierrmax, level, nsteps, i

 call setup_binary(n, 1.e-2_dp, st0)
 call admtt_solve(st0, ierr)
 e0 = admtt_energy(st0)
 ierrmax = 0
 do level = 1, 2
    st = st0
    if (allocated(r%x)) deallocate(r%x, r%p, r%h, r%pim)     ! restart from the initial state
    nsteps = 2*level
    dt = 0.8_dp/nsteps
    do i = 1, nsteps
       call admtt_step(st, dt, tol, 50, r, ierr)
       ierrmax = max(ierrmax, ierr)
    enddo
    call admtt_solve(st, ierr)
    err(level) = abs(admtt_energy(st) - e0)
 enddo
 ! momentum and angular momentum of the particles alone and with the field
 call momenta(st0, pp0, jp0, pt0, jt0)
 call momenta(st, pp, jp, pt, jt)
 write(*,'(a,2es10.2,a,2es10.2)') '     change of P (particles, total) ', norm2(pp-pp0), norm2(pt-pt0), &
       '; of J ', norm2(jp-jp0), norm2(jt-jt0)
 ! back to the start
 do i = 1, nsteps
    call admtt_step(st, -dt, tol, 50, r, ierr)
 enddo
 drev = max(maxval(abs(st%x - st0%x)), maxval(abs(st%p - st0%p))/maxval(abs(st0%p)), &
            maxval(abs(st%h - st0%h))/maxval(abs(st0%h)))
 nfail = 0
 call checkval(ierrmax, 0, 0, nfail(1), 'implicit stages converge')
 call checkval(err(1)/err(2), 4._dp, 1.2_dp, nfail(2), 'energy error ratio on halving dt')
 call checkval(drev, 0._dp, 1.e-7_dp, nfail(3), 'reversibility')
 write(*,'(a,2es10.2,a,es10.2)') '     energy errors ', err, ' of total ', e0
 call update_test_scores(ntests, nfail, npass)

end subroutine test_evolution

!-----------------------------------------------------------------------
!+
!  A compact particle at rest does not excite the field: the field stays
!  at the level of the mesh anisotropy of the particle and the energy is
!  conserved. This fails within a few steps if the field is not
!  band-limited or if its curvature mixes derivative stencils.
!+
!-----------------------------------------------------------------------
subroutine test_particle_at_rest(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16, nsteps = 15
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 type(rates_t) :: r
 real(dp) :: e0, hmax
 integer  :: nfail(2), ierr, i

 mesh = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-8._dp, -8._dp, -8._dp/))
 call admtt_init(st, mesh, 1)
 st%m = 0.5_dp
 st%x(:,1) = (/-0.8_dp, 0.3_dp, 0.1_dp/)
 call admtt_solve(st, ierr)
 e0   = admtt_energy(st)
 hmax = 0._dp
 do i = 1, nsteps
    call admtt_step(st, 0.4_dp*mesh%dx, 1.e-9_dp, 50, r, ierr)
    hmax = max(hmax, maxval(abs(st%h)))
 enddo
 call admtt_solve(st, ierr)
 nfail = 0
 call checkval(hmax < 0.02_dp, .true., nfail(1), 'field stays small')
 call checkval(admtt_energy(st), e0, 1.e-4_dp*e0, nfail(2), 'energy conserved')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_particle_at_rest

!-----------------------------------------------------------------------
!+
!  A Gaussian particle at rest stays at rest: its self-energy does not
!  depend on where it sits within a cell. With cubic B-spline particles
!  the displacement in this test is thirty times the tolerance.
!+
!-----------------------------------------------------------------------
subroutine test_self_force(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16, nsteps = 12
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 type(rates_t) :: r
 real(dp) :: x0(3)
 integer  :: nfail(1), ierr, i

 mesh = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-8._dp, -8._dp, -8._dp/), sigma=1._dp)
 call admtt_init(st, mesh, 1)
 st%m = 0.17_dp
 x0   = (/-2.3_dp, 0.3_dp, 0.1_dp/)
 st%x(:,1) = x0
 do i = 1, nsteps
    call admtt_step(st, 0.4_dp*mesh%dx, 1.e-9_dp, 50, r, ierr)
 enddo
 nfail = 0
 call checkval(maxval(abs(st%x(:,1) - x0)), 0._dp, 3.e-4_dp, nfail(1), 'displacement of a particle at rest')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_self_force

!-----------------------------------------------------------------------
!+
!  Energy of two holes after changing by eps component i of the position
!  of hole a, or of its momentum
!+
!-----------------------------------------------------------------------
function moved_energy(st0, a, i, eps, momentum) result(energy)
 type(admtt_t), intent(in) :: st0
 integer,       intent(in) :: a, i
 real(dp),      intent(in) :: eps
 logical,       intent(in) :: momentum
 type(admtt_t) :: st
 real(dp) :: energy
 integer  :: ierr

 st = st0
 if (momentum) then
    st%p(i,a) = st%p(i,a) + eps
 else
    st%x(i,a) = st%x(i,a) + eps
 endif
 call admtt_solve(st, ierr)
 energy = admtt_energy(st)

end function moved_energy

!-----------------------------------------------------------------------
!+
!  Holes carried as punctures. One hole at a symmetric point of the
!  mesh: its charge times the regular conformal factor is its mass, no
!  force acts on it, and the lapse times the conformal factor has the
!  pole of the static slicing of a wormhole. Two holes: the forces are exact
!  derivatives of the Hamiltonian, attractive, and nearly opposite; with
!  momentum their velocities and forces are exact derivatives too and
!  the energy is conserved as they move.
!+
!-----------------------------------------------------------------------
subroutine test_holes(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 ! steps of the differences: small enough for the truncation error, large
 ! enough that the error of the solved energy does not show
 real(dp), parameter :: eps = 2.e-5_dp, epsp = 1.e-3_dp, epsx = 3.e-4_dp
 type(mesh_t)  :: mesh
 type(admtt_t) :: st, s2
 type(rates_t) :: r
 real(dp), allocatable :: dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: v(3,2), f(3,2), fd, e0, err(2)
 integer  :: nfail(10), ierr, i, level

 ! mesh spacing half the mass, short-range fields two cells wide
 mesh = mesh_t(n=n, order=4, dx=0.5_dp, xmin=(/-4._dp, -4._dp, -4._dp/), sigma=2._dp)
 allocate(dhdt(n,n,n,6), dpimdt(n,n,n,6))
 nfail = 0
 call admtt_init(st, mesh, 1)
 st%m = 1._dp
 st%hole = .true.
 st%x(:,1) = 0.5_dp*mesh%dx       ! centre of a cell
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v(:,1:1), f(:,1:1), dhdt, dpimdt)
 call checkval(ierr, 0, 0, nfail(1), 'elliptic solves converge')
 call checkval(st%alpha(1)*st%preg(1), 1._dp, 1.e-10_dp, nfail(2), 'charge x regular conformal factor = mass')
 call checkval(maxval(abs(f(:,1))), 0._dp, 1.e-8_dp, nfail(3), 'no force on a hole at a symmetric point')
 ! N Psi is 1 - alpha/2r for the static slicing and 1 if the lapse were regular
 call checkval(minval(st%lam(:,:,:,1)*st%pf) < 0.7_dp, .true., nfail(4), 'lapse has the pole of the static slicing')
 write(*,'(a,2f8.4)') '     smallest lapse and lapse x Psi ', minval(st%lam(:,:,:,1)), minval(st%lam(:,:,:,1)*st%pf)

 call admtt_init(st, mesh, 2)
 st%m = (/1._dp, 0.6_dp/)
 st%hole = .true.
 st%tol  = 1.e-13_dp
 st%x(:,1) = (/-1.43_dp, 0.11_dp, 0.07_dp/)
 st%x(:,2) = (/ 1.61_dp, -0.2_dp, 0.15_dp/)
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v, f, dhdt, dpimdt)
 fd = -(moved_energy(st, 1, 1, eps, .false.) - moved_energy(st, 1, 1, -eps, .false.))/(2._dp*eps)
 call checkval(f(1,1), fd, 1.e-4_dp*abs(fd), nfail(5), 'force on a hole = -dH/dx')
 call checkval(f(1,1) > 0._dp .and. f(1,2) < 0._dp, .true., nfail(6), 'holes attract')
 call checkval(abs(f(1,1) + f(1,2))/abs(f(1,1)), 0._dp, 0.1_dp, nfail(7), 'forces nearly opposite')
 write(*,'(a,2es11.3,a,2f8.4)') '     forces along x ', f(1,:), '  charges ', st%alpha

 ! lighter holes with momentum in a box many masses across, and the field
 ! momentum of Bowen-York data
 mesh = mesh_t(n=n, order=4, dx=0.75_dp, xmin=(/-6._dp, -6._dp, -6._dp/), sigma=1.5_dp)
 call admtt_init(st, mesh, 2)
 st%m = (/0.5_dp, 0.3_dp/)
 st%hole = .true.
 st%tol  = 1.e-11_dp
 st%x(:,1) = (/-1.43_dp, 0.11_dp, 0.07_dp/)
 st%x(:,2) = (/ 1.61_dp, -0.2_dp, 0.15_dp/)
 st%p(:,1) = (/ 0.04_dp, 0.025_dp, -0.01_dp/)
 st%p(:,2) = (/-0.03_dp, 0.015_dp, 0.02_dp/)
 call admtt_solve(st, ierr)
 call admtt_bowen_york(st)
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v, f, dhdt, dpimdt)
 fd = (moved_energy(st, 2, 1, epsp, .true.) - moved_energy(st, 2, 1, -epsp, .true.))/(2._dp*epsp)
 call checkval(v(1,2), fd, 1.e-4_dp, nfail(8), 'velocity of a moving hole = dH/dp')
 fd = -(moved_energy(st, 2, 2, epsx, .false.) - moved_energy(st, 2, 2, -epsx, .false.))/(2._dp*epsx)
 call checkval(f(2,2), fd, 2.e-3_dp, nfail(9), 'force on a moving hole = -dH/dx')

 ! with the field held fixed the holes move and the energy error falls
 ! as dt^2 (wormholes cannot yet be evolved with the field)
 st%freeze_field = .true.
 e0 = admtt_energy(st)
 do level = 1, 2
    s2 = st
    if (allocated(r%x)) deallocate(r%x, r%p, r%h, r%pim)
    do i = 1, 2*level
       call admtt_step(s2, 0.3_dp/(2*level), 1.e-10_dp, 50, r, ierr)
    enddo
    call admtt_solve(s2, ierr)
    err(level) = abs(admtt_energy(s2) - e0)
 enddo
 call checkval(err(1)/err(2), 4._dp, 0.5_dp, nfail(10), 'energy error of moving holes ratio on halving dt')
 write(*,'(a,2es10.2)') '     energy errors of moving holes ', err
 call update_test_scores(ntests, nfail, npass)

end subroutine test_holes

!-----------------------------------------------------------------------
!+
!  The analytic short-range momentum field of a hole: its divergence is
!  the smooth source, its gradients agree with differences, and near
!  the hole it is the Bowen-York tensor
!+
!-----------------------------------------------------------------------
subroutine test_hole_field(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp), parameter :: pi = 3.1415926535897932384626433832795_dp, eps = 1.e-5_dp
 type(hole_tables_t) :: tab
 real(dp) :: d(3), p(3), dd(3), xf(3,3), rho(3), dxf(3,3,3), drho(3,3)
 real(dp) :: xp(3,3), xm(3,3), rp(3), rm(3), dum3(3,3,3), dum2(3,3), nv(3), by(3,3), r
 real(dp) :: errdiv, errgrad, errby
 integer  :: nfail(3), i, k, l

 call hole_tables(0.7_dp, tab)
 d = (/0.9_dp, -0.4_dp, 0.6_dp/)
 p = (/0.3_dp, -0.2_dp, 0.5_dp/)
 call hole_momentum_field(tab, d, p, .true., xf, rho, dxf, drho)
 errgrad = 0._dp
 do l = 1, 3
    dd = d; dd(l) = d(l) + eps
    call hole_momentum_field(tab, dd, p, .false., xp, rp, dum3, dum2)
    dd(l) = d(l) - eps
    call hole_momentum_field(tab, dd, p, .false., xm, rm, dum3, dum2)
    errgrad = max(errgrad, maxval(abs(dxf(:,:,l) - (xp - xm)/(2._dp*eps))), &
                           maxval(abs(drho(:,l) - (rp - rm)/(2._dp*eps))))
 enddo
 errdiv = 0._dp
 do i = 1, 3
    errdiv = max(errdiv, abs(dxf(i,1,1) + dxf(i,2,2) + dxf(i,3,3) - rho(i)))
 enddo
 ! close to the hole
 d = 0.03_dp*d
 r = norm2(d)
 nv = d/r
 call hole_momentum_field(tab, d, p, .false., xf, rho, dxf, drho)
 do k = 1, 3
    do i = 1, 3
       by(i,k) = p(i)*nv(k) + p(k)*nv(i) + nv(i)*nv(k)*dot_product(p, nv)
    enddo
    by(k,k) = by(k,k) - dot_product(p, nv)
 enddo
 by = -3._dp*by/(32._dp*pi*r**2)
 errby = maxval(abs(xf - by))/maxval(abs(by))
 nfail = 0
 call checkval(errgrad, 0._dp, 1.e-8_dp, nfail(1), 'gradients of the hole momentum field')
 call checkval(errdiv, 0._dp, 1.e-12_dp, nfail(2), 'divergence of the field = smooth source')
 call checkval(errby, 0._dp, 1.e-3_dp, nfail(3), 'Bowen-York tensor near the hole')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_hole_field

!-----------------------------------------------------------------------
!+
!  Constraints (H, -H_i) from the kernel for the conformally flat metric
!  with conformal factor of radial derivatives f(0:3) and the momentum
!  Psi^-4 X, X divergence-free (so that d_k (g_ij pi^jk) = 0), at
!  separation d from the centre
!+
!-----------------------------------------------------------------------
subroutine conformal_constraints(f, d, x, con)
 real(dp), intent(in)  :: f(0:3), d(3), x(3,3)
 real(dp), intent(out) :: con(4)
 real(dp) :: psi, dpsi(3), d2psi(6), d3psi(3,6), g(6), dg(6,3), d2g(6,6), dv(3), pim(6)
 integer  :: i, j, k, l

 psi = f(0)
 call radial_derivs(f, d, dpsi, d2psi, d3psi)
 g = 0._dp; dg = 0._dp; d2g = 0._dp
 do i = 1, 3
    g(ipack(i,i)) = psi**4
    do k = 1, 3
       dg(ipack(i,i),k) = 4._dp*psi**3*dpsi(k)
       do l = k, 3
          d2g(ipack(i,i),ipack(k,l)) = 12._dp*psi**2*dpsi(k)*dpsi(l) + 4._dp*psi**3*d2psi(ipack(k,l))
       enddo
    enddo
 enddo
 do j = 1, 3
    do i = 1, j
       pim(ipack(i,j)) = x(i,j)/psi**4
    enddo
    dv(j) = 0._dp           ! q_j = d_k (g_jl pi^lk) = d_k X^jk = 0
 enddo
 call admtt_constraints(g, dg, d2g, dv, pim, con)

end subroutine conformal_constraints

!-----------------------------------------------------------------------
!+
!  The maximal trumpet: the areal radius tends to 3m/2 at the puncture,
!  the radial derivatives agree with differences, the conformal factor
!  and momentum satisfy all four constraints through the generated
!  kernel, and the short-range momentum field is divergence-free up to
!  its smooth source and equals the full trumpet momentum near the hole
!+
!-----------------------------------------------------------------------
subroutine test_trumpet_profile(ntests, npass)
 integer, intent(inout) :: ntests, npass
 real(dp), parameter :: m = 1.3_dp, s = 0.4_dp, eps = 1.e-5_dp
 type(hole_tables_t) :: tab
 real(dp) :: f(0:3), fp(0:3), fm(0:3), d(3), xf(3,3), xs(3,3), rho(3), dxf(3,3,3), drho(3,3)
 real(dp) :: con(4), errd, errc, scale, errdiv, errnear, r
 integer  :: nfail(5), i, ir

 nfail = 0
 call checkval(trumpet_areal_radius(1.e-6_dp, m), 1.5_dp*m, 1.e-6_dp, nfail(1), 'trumpet areal radius at the puncture')
 ! derivatives of the cut-off profile, including in the transition
 errd = 0._dp
 do ir = 1, 6
    r = 0.15_dp + 0.4_dp*ir
    call trumpet_conformal(m, s, r, .false., f)
    call trumpet_conformal(m, s, r + eps, .false., fp)
    call trumpet_conformal(m, s, r - eps, .false., fm)
    errd = max(errd, maxval(abs(f(1:3) - (fp(0:2) - fm(0:2))/(2._dp*eps))/(abs(f(1:3)) + 1.e-3_dp)))
 enddo
 call checkval(errd, 0._dp, 1.e-6_dp, nfail(2), 'radial derivatives of the trumpet profile')
 ! constraints, from close to the puncture to the far field
 errc = 0._dp
 do ir = 1, 5
    d = (/0.31_dp, -0.52_dp, 0.79_dp/)*0.25_dp*2._dp**(ir - 3)
    call trumpet_conformal(m, s, norm2(d), .true., f)
    f(0) = f(0) + 1._dp
    xf = trumpet_full_momentum(d, trumpet_kappa(m))
    call conformal_constraints(f, d, xf, con)
    scale = abs(f(0)*(f(2) + 2._dp*f(1)/norm2(d)))/(2._dp*3.14159_dp)     ! size of Psi Laplacian(Psi)/2 pi
    errc  = max(errc, maxval(abs(con))/scale)
 enddo
 call checkval(errc, 0._dp, 1.e-12_dp, nfail(3), 'trumpet satisfies the constraints')
 ! short-range momentum field
 call hole_tables(s, tab)
 d = (/0.9_dp, -0.4_dp, 0.6_dp/)*s
 call trumpet_momentum_field(tab, d, trumpet_kappa(m), .true., xf, rho, dxf, drho)
 errdiv = 0._dp
 do i = 1, 3
    errdiv = max(errdiv, abs(dxf(i,1,1) + dxf(i,2,2) + dxf(i,3,3) - rho(i))/maxval(abs(rho)))
 enddo
 d  = 1.e-3_dp*d
 call trumpet_momentum_field(tab, d, trumpet_kappa(m), .false., xf, rho, dxf, drho)
 xs = trumpet_full_momentum(d, trumpet_kappa(m))
 errnear = maxval(abs(xf - xs))/maxval(abs(xs))
 call checkval(errdiv, 0._dp, 1.e-12_dp, nfail(4), 'divergence of the trumpet momentum = source')
 call checkval(errnear, 0._dp, 1.e-6_dp, nfail(5), 'short-range trumpet momentum near the hole')
 write(*,'(a,es10.2)') '     largest relative constraint of the trumpet ', errc
 call update_test_scores(ntests, nfail, npass)

end subroutine test_trumpet_profile

!-----------------------------------------------------------------------
!+
!  Holes carried as trumpets. One trumpet at a symmetric point: no force,
!  no charge, and a lapse that vanishes at the puncture. Two trumpets
!  with momentum in a small field: velocities and forces, including the
!  motion of the masks of the field, are exact derivatives of the
!  Hamiltonian. (Evolution needs resolved holes and is too slow for the
!  unit tests.) With scale = .true. each trumpet has its scale as an
!  unknown, and the conformal factor without its singular part is one
!  at the hole.
!+
!-----------------------------------------------------------------------
subroutine test_trumpets(ntests, npass, scale)
 integer, intent(inout) :: ntests, npass
 logical, intent(in)    :: scale
 integer, parameter :: n = 16
 real(dp), parameter :: epsp = 1.e-3_dp, epsx = 3.e-4_dp, epsf = 1.e-4_dp
 real(dp), parameter :: trumpet_cells_small = 1.5_dp
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 real(dp), allocatable :: dhdt(:,:,:,:), dpimdt(:,:,:,:), dh(:,:,:,:), dpim(:,:,:,:)
 real(dp) :: v(3,2), f(3,2), fd, nmin, dv
 integer  :: nfail(7), ierr

 allocate(dhdt(n,n,n,6), dpimdt(n,n,n,6), dh(n,n,n,6), dpim(n,n,n,6))
 nfail = 0
 ! one trumpet of mass 1 at the centre of a cell, two mesh spacings per
 ! mass; the box is too small for the default width of the short-range
 ! fields, so a narrower one is used, which suffices for exactness
 mesh = mesh_t(n=n, order=4, dx=0.5_dp, xmin=(/-4._dp, -4._dp, -4._dp/), sigma=2._dp)
 call admtt_init(st, mesh, 1)
 st%m = 1._dp
 st%hole = .true.; st%trumpet = .true.
 st%trumpet_cells = trumpet_cells_small
 st%trumpet_scale = scale
 st%x(:,1) = 0.5_dp*mesh%dx
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v(:,1:1), f(:,1:1), dhdt, dpimdt)
 nmin = minval(st%lam(:,:,:,1))
 call checkval(ierr, 0, 0, nfail(1), 'elliptic solves converge (trumpet)')
 call checkval(maxval(abs(f(:,1))) + merge(abs(st%preg(1) - 1._dp), abs(st%alpha(1)), scale), 0._dp, 1.e-8_dp, &
               nfail(2), 'no force and no charge on a trumpet at a symmetric point')
 if (scale) write(*,'(a,es12.4)') '     scale of the trumpet less one ', st%alpha(1) - 1._dp
 call checkval(nmin > 0._dp .and. nmin < 0.3_dp, .true., nfail(3), 'lapse vanishes at the trumpet')

 ! two trumpets with momentum, two mesh spacings per unit mass (too few
 ! for their attraction to exceed the force from the position of each
 ! within its cell, so only exactness is tested)
 call two_trumpets(st, n, ierr, scale)
 mesh = st%mesh
 ! a small field as well, so that the masks of the trumpets move through it
 call random_field(st%h)
 st%pim = st%pim + 1.e-5_dp*cshift(st%h, 2, 2)
 st%h   = 1.e-3_dp*st%h
 call tt_project(st%mesh, st%h)
 call tt_project(st%mesh, st%pim)
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v, f, dhdt, dpimdt)
 ! directions for the field derivatives
 call random_field(dh)
 dpim = cshift(dh, 4, 3)
 call tt_project(st%mesh, dh)
 call tt_project(st%mesh, dpim)
 dv = mesh%dx**3
 st%tol = 1.e-13_dp      ! differences of the energy need tight solves
 fd = (shifted_energy(st, 3, 1, 1, dh, dpim, epsf) - shifted_energy(st, 3, 1, 1, dh, dpim, -epsf))/(2._dp*epsf)
 call checkval(-dv*tensor_dot(dpimdt, dh), fd, 1.e-5_dp*max(abs(fd), 0.2_dp), nfail(6), &
               'dpi/dt = -dH/dh with trumpets')
 fd = (shifted_energy(st, 4, 1, 1, dh, dpim, epsf) - shifted_energy(st, 4, 1, 1, dh, dpim, -epsf))/(2._dp*epsf)
 call checkval(dv*tensor_dot(dhdt, dpim), fd, 1.e-5_dp*max(abs(fd), 0.2_dp), nfail(7), &
               'dh/dt = dH/dpi with trumpets')
 fd = (moved_energy(st, 2, 1, epsp, .true.) - moved_energy(st, 2, 1, -epsp, .true.))/(2._dp*epsp)
 call checkval(v(1,2), fd, 1.e-4_dp, nfail(4), 'velocity of a moving trumpet = dH/dp')
 fd = -(moved_energy(st, 1, 2, epsx, .false.) - moved_energy(st, 1, 2, -epsx, .false.))/(2._dp*epsx)
 call checkval(f(2,1), fd, 1.e-5_dp, nfail(5), 'force on a moving trumpet = -dH/dx')

 write(*,'(a,es10.2,a,2es11.3)') '     smallest lapse ', nmin, '; forces along x ', f(1,:)
 call update_test_scores(ntests, nfail, npass)

end subroutine test_trumpets

!-----------------------------------------------------------------------
!+
!  A trumpet at rest away from the symmetric points of the mesh feels
!  only a small force from its position within a cell, at four mesh
!  spacings per mass in a box wide enough for its short-range fields
!+
!-----------------------------------------------------------------------
subroutine test_trumpet_lattice(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 48, noff = 3
 real(dp), parameter :: off(3,noff) = reshape((/1.0_dp, 0.7_dp, 0.4_dp, 2.9_dp, 2.03_dp, 1.16_dp, &
                                                0.37_dp, 0.11_dp, 0.07_dp/), (/3, noff/))
 type(mesh_t)  :: mesh
 type(admtt_t) :: st
 real(dp), allocatable :: dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: v(3,1), f(3,1), fmax
 integer  :: nfail(2), ierr, i, ierrmax

 allocate(dhdt(n,n,n,6), dpimdt(n,n,n,6))
 nfail = 0
 fmax = 0._dp; ierrmax = 0
 mesh = mesh_t(n=n, order=4, dx=0.25_dp, xmin=(/-6._dp, -6._dp, -6._dp/), sigma=2._dp)
 do i = 1, noff
    call admtt_init(st, mesh, 1)
    st%m = 1._dp
    st%hole = .true.; st%trumpet = .true.
    st%x(:,1) = off(:,i)*mesh%dx
    call admtt_solve(st, ierr)
    call admtt_derivs(st, v, f, dhdt, dpimdt)
    ierrmax = max(ierrmax, abs(ierr))
    fmax = max(fmax, norm2(f(:,1)))
 enddo
 call checkval(ierrmax, 0, 0, nfail(1), 'elliptic solves converge (trumpet off the symmetric points)')
 write(*,'(a,es10.2)') '     largest force on a trumpet at rest within a cell ', fmax
 call checkval(fmax, 0._dp, 1.e-4_dp, nfail(2), 'small force on a trumpet at rest within a cell')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_trumpet_lattice

!-----------------------------------------------------------------------
!+
!  Two trumpets with momentum on a small mesh (n^3, two spacings per unit
!  mass), with the Bowen-York momentum and no field. The box is too small
!  for the default width of the short-range fields, so a narrower one is
!  used, which suffices for exactness.
!+
!-----------------------------------------------------------------------
subroutine two_trumpets(st, n, ierr, scale)
 type(admtt_t), intent(inout) :: st
 integer,       intent(in)    :: n
 integer,       intent(out)   :: ierr
 logical,       intent(in), optional :: scale
 real(dp), parameter :: trumpet_cells_small = 1.5_dp
 type(mesh_t) :: mesh

 mesh = mesh_t(n=n, order=4, dx=0.5_dp, xmin=(/-4._dp, -4._dp, -4._dp/), sigma=2._dp)
 call admtt_init(st, mesh, 2)
 st%m = (/1._dp, 0.8_dp/)
 st%hole = .true.; st%trumpet = .true.
 st%trumpet_cells = trumpet_cells_small
 if (present(scale)) st%trumpet_scale = scale
 st%tol  = 1.e-11_dp
 st%x(:,1) = (/-1.43_dp, 0.11_dp, 0.07_dp/)
 st%x(:,2) = (/ 1.61_dp, -0.2_dp, 0.15_dp/)
 st%p(:,1) = (/ 0.04_dp, 0.025_dp, -0.01_dp/)
 st%p(:,2) = (/-0.03_dp, 0.015_dp, 0.02_dp/)
 call admtt_solve(st, ierr)
 call admtt_bowen_york(st)

end subroutine two_trumpets

!-----------------------------------------------------------------------
!+
!  Initial data set by velocity: two trumpets with zero momentum are
!  not at rest, the momenta that hold them at rest and those that give
!  prescribed velocities are found, with the Bowen-York field momentum
!  consistent with them
!+
!-----------------------------------------------------------------------
subroutine test_set_velocity(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16
 real(dp), parameter :: tol = 1.e-9_dp
 type(admtt_t) :: st
 real(dp), allocatable :: dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: v(3,2), vel(3,2), f(3,2), v0(3,2), res, prest(3,2)
 integer  :: nfail(5), ierr, its

 allocate(dhdt(n,n,n,6), dpimdt(n,n,n,6))
 nfail = 0
 call two_trumpets(st, n, ierr)
 ! the velocities are found to about a hundred times the tolerance of the solves
 st%tol = 1.e-12_dp
 ! velocities with zero momentum
 st%p = 0._dp
 call admtt_solve(st, ierr)
 call admtt_bowen_york(st)
 call admtt_solve(st, ierr)
 call admtt_derivs(st, v0, f, dhdt, dpimdt)
 call checkval(maxval(abs(v0)) > 1.e-3_dp, .true., nfail(1), 'trumpets with zero momentum are not at rest')
 ! at rest
 v = 0._dp
 call admtt_set_velocity(st, v, .true., tol, 20, its, res, ierr)
 prest = st%p
 call checkval(ierr, 0, 0, nfail(2), 'momenta for trumpets at rest are found')
 call checkval(maxval(abs(prest)) > 1.e-3_dp, .true., nfail(3), 'trumpets at rest have momentum')
 write(*,'(a,i3,a,6es10.2)') '     at rest after ', its, ' iterations: p = ', prest
 ! prescribed velocities, checked by an independent evaluation
 v(:,1) = (/ 0.01_dp, 0.05_dp, 0._dp/)
 v(:,2) = (/-0.02_dp, -0.06_dp, 0.01_dp/)
 call admtt_set_velocity(st, v, .true., tol, 20, its, res, ierr)
 call checkval(ierr, 0, 0, nfail(4), 'momenta for given velocities are found')
 call admtt_solve(st, ierr)
 call admtt_bowen_york(st)
 call admtt_solve(st, ierr)
 call admtt_derivs(st, vel, f, dhdt, dpimdt)
 call checkval(maxval(abs(vel - v)), 0._dp, 10._dp*tol, nfail(5), 'velocities are those asked for')
 write(*,'(a,i3,a,6es10.2)') '     moving after  ', its, ' iterations: p = ', st%p
 call update_test_scores(ntests, nfail, npass)

end subroutine test_set_velocity

!-----------------------------------------------------------------------
!+
!  Relaxation of the field around two trumpets held fixed: the energy
!  never rises and the rate of change of the field falls
!+
!-----------------------------------------------------------------------
subroutine test_relax(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 16, nrelax = 10
 real(dp), parameter :: dt = 0.15_dp, gam = 0.03_dp
 type(admtt_t) :: st
 real(dp) :: e(0:nrelax), res(0:nrelax)
 integer  :: nfail(3), ierr, ierrmax, its, i

 nfail = 0
 call two_trumpets(st, n, ierr)
 ierrmax = abs(ierr)
 call admtt_relax(st, dt, gam, 0._dp, 0, its, res(0), ierr)
 e(0) = admtt_energy(st)
 do i = 1, nrelax
    call admtt_relax(st, dt, gam, 0._dp, 1, its, res(i), ierr)
    ierrmax = max(ierrmax, abs(ierr))
    e(i) = admtt_energy(st)
 enddo
 write(*,'(a,2es11.3,a,2es11.3)') '     energy ', e(0), e(nrelax), '; field rate ', res(0), res(nrelax)
 call checkval(ierrmax, 0, 0, nfail(1), 'elliptic solves converge (relaxation)')
 call checkval(all(e(1:nrelax) <= e(0:nrelax-1) + 1.e-12_dp), .true., nfail(2), &
               'energy never rises during relaxation')
 call checkval(res(nrelax) < 0.5_dp*res(0), .true., nfail(3), 'relaxation reduces the rate of the field')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_relax

!-----------------------------------------------------------------------
!+
!  Isolated mesh: the transposed operators are still the transpose of
!  the linearised constraints; and for one moving particle the
!  conformal factor and the lapse at the edge of the mesh have the
!  fall-off of the energy, E/2r and 1 - E/r, and the velocity is the
!  derivative of the energy with respect to the momentum
!+
!-----------------------------------------------------------------------
subroutine test_isolated(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 24
 real(dp), parameter :: eps = 2.e-3_dp
 type(admtt_t) :: st
 type(mesh_t)  :: mesh
 real(dp), allocatable :: dxdt(:,:), dpdt(:,:), dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: errlin, errtr, e0, ep, em, redge, v(3), errv
 integer  :: nfail(6), ierr, ierrmax, i

 nfail = 0
 call setup_binary(12, 1.e-2_dp, st)
 st%mesh%periodic = .false.
 call check_linearisation(st, errlin, errtr)
 call checkval(errlin, 0._dp, 1.e-7_dp, nfail(1), 'linearised constraints vs differences (isolated mesh)')
 call checkval(errtr, 0._dp, 1.e-12_dp, nfail(2), 'transpose of the constraint Jacobian (isolated mesh)')

 mesh = mesh_t(n=n, order=4, dx=1._dp, xmin=(/-11.5_dp, -11.5_dp, -11.5_dp/), sigma=2._dp, periodic=.false.)
 call admtt_init(st, mesh, 1)
 st%freeze_field = .true.
 st%m = 0.5_dp
 st%x(:,1) = (/-0.8_dp, 0.3_dp, 0.1_dp/)
 st%p(:,1) = (/0.12_dp, 0.05_dp, -0.03_dp/)
 allocate(dxdt(3,1), dpdt(3,1), dhdt(n,n,n,6), dpimdt(n,n,n,6))
 call admtt_solve(st, ierr)
 ierrmax = ierr
 e0 = admtt_energy(st)
 call admtt_derivs(st, dxdt, dpdt, dhdt, dpimdt)
 v = dxdt(:,1)
 ! the last node along x through the middle of the mesh
 redge = norm2(mesh%xmin + (/n - 1, n/2, n/2/)*mesh%dx - st%x(:,1))
 print '(a,f9.6,a,f9.6,a,f9.6)', '     isolated particle: energy ', e0, ', 2 r (Psi - 1) at the edge ', &
       2._dp*redge*st%psi(n, n/2 + 1, n/2 + 1), ', r (1 - lapse) ', redge*(1._dp - st%lam(n, n/2 + 1, n/2 + 1, 1))
 call checkval(2._dp*redge*st%psi(n, n/2 + 1, n/2 + 1), e0, 0.04_dp, nfail(3), 'conformal factor at the edge is E/2r')
 call checkval(redge*(1._dp - st%lam(n, n/2 + 1, n/2 + 1, 1)), e0, 0.08_dp, nfail(4), 'lapse at the edge is 1 - E/r')
 errv = 0._dp
 do i = 1, 3
    st%p(i,1) = st%p(i,1) + eps
    call admtt_solve(st, ierr)
    ierrmax = max(ierrmax, ierr)
    ep = admtt_energy(st)
    st%p(i,1) = st%p(i,1) - 2._dp*eps
    call admtt_solve(st, ierr)
    ierrmax = max(ierrmax, ierr)
    em = admtt_energy(st)
    st%p(i,1) = st%p(i,1) + eps
    errv = max(errv, abs((ep - em)/(2._dp*eps) - v(i)))
 enddo
 print '(a,3es12.4,a,es10.2)', '     velocity ', v, ', largest difference from dH/dp ', errv
 ! the centred difference is good to eps^2
 call checkval(errv, 0._dp, 5.e-6_dp, nfail(5), 'velocity is dH/dp on an isolated mesh')
 call checkval(ierrmax, 0, 0, nfail(6), 'solves converged on an isolated mesh')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_isolated

!-----------------------------------------------------------------------
!+
!  Nested patches: the linearised constraints and their transpose for
!  a trumpet and a cloud with a random field on two levels, and a
!  moving cloud on two levels, whose velocity must be dH/dp
!+
!-----------------------------------------------------------------------
subroutine test_patches(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n2 = 32
 real(dp), parameter :: eps = 2.e-3_dp
 type(admtt_t) :: st
 type(mesh_t)  :: mesh
 real(dp), allocatable :: dxdt(:,:), dpdt(:,:), dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: errlin, errtr, e0, ep, em, redge, v(3), errv
 integer  :: nfail(6), ierr, ierrmax, i, lo(3,2)

 nfail = 0
 ! the projection of the momentum of the hole uses the preconditioner,
 ! which needs patches that start at multiples of 16 nodes
 lo(:,1) = 0
 lo(:,2) = n2/2
 mesh = mesh_t(n=n2, order=4, dx=0.5_dp, xmin=(/-7.75_dp, -7.75_dp, -7.75_dp/), sigma=2._dp)
 call mesh_set_patches(mesh, (/0, 1/), lo)
 call admtt_init(st, mesh, 2)
 st%trumpet_cells = 1.5_dp
 st%hole    = (/.true., .false./)
 st%trumpet = (/.true., .false./)
 st%m = (/1._dp, 0.3_dp/)
 st%width = (/0.8_dp, 0.9_dp/)
 st%x(:,1) = (/0.11_dp, -0.07_dp, 0.19_dp/)
 st%x(:,2) = (/2.41_dp, -1.22_dp, -0.4_dp/)
 st%p(:,1) = (/0.03_dp, -0.02_dp, 0.01_dp/)
 st%p(:,2) = (/-0.01_dp, -0.09_dp, 0.04_dp/)
 call random_field(st%h)
 st%pim = cshift(st%h, 3, 1)
 st%h   = 1.e-2_dp*st%h
 st%pim = 1.e-2_dp*st%pim/(32._dp*3.14159_dp)
 call check_linearisation(st, errlin, errtr)
 call checkval(errlin, 0._dp, 1.e-6_dp, nfail(1), 'linearised constraints vs differences (nested patches)')
 call checkval(errtr, 0._dp, 1.e-12_dp, nfail(2), 'transpose of the constraint Jacobian (nested patches)')

 mesh = mesh_t(n=n2, order=4, dx=0.75_dp, xmin=(/-11.6_dp, -11.6_dp, -11.6_dp/), sigma=2._dp)
 call mesh_set_patches(mesh, (/0, 1/), lo)
 call admtt_init(st, mesh, 1)
 st%freeze_field = .true.
 st%m = 0.5_dp
 st%width = 1._dp
 st%x(:,1) = (/-0.8_dp, 0.3_dp, 0.1_dp/)
 st%p(:,1) = (/0.12_dp, 0.05_dp, -0.03_dp/)
 allocate(dxdt(3,1), dpdt(3,1), dhdt(n2,n2,2*n2,6), dpimdt(n2,n2,2*n2,6))
 call admtt_solve(st, ierr)
 ierrmax = ierr
 e0 = admtt_energy(st)
 call admtt_derivs(st, dxdt, dpdt, dhdt, dpimdt)
 v = dxdt(:,1)
 ! the last node of the root along x through its middle; st%lam there
 ! is the lapse, the cell of a node of the root being the unit volume
 redge = norm2(mesh_node(mesh, n2, n2/2 + 1, n2/2 + 1) - st%x(:,1))
 print '(a,f9.6,a,f9.6,a,f9.6)', '     particle on two levels: energy ', e0, ', 2 r (Psi - 1) at the edge ', &
       2._dp*redge*st%psi(n2, n2/2 + 1, n2/2 + 1), ', r (1 - lapse) ', redge*(1._dp - st%lam(n2, n2/2 + 1, n2/2 + 1, 1))
 call checkval(2._dp*redge*st%psi(n2, n2/2 + 1, n2/2 + 1), e0, 0.04_dp, nfail(3), 'conformal factor at the edge is E/2r')
 call checkval(redge*(1._dp - st%lam(n2, n2/2 + 1, n2/2 + 1, 1)), e0, 0.1_dp, nfail(4), 'lapse at the edge is 1 - E/r')
 errv = 0._dp
 do i = 1, 3
    st%p(i,1) = st%p(i,1) + eps
    call admtt_solve(st, ierr)
    ierrmax = max(ierrmax, ierr)
    ep = admtt_energy(st)
    st%p(i,1) = st%p(i,1) - 2._dp*eps
    call admtt_solve(st, ierr)
    ierrmax = max(ierrmax, ierr)
    em = admtt_energy(st)
    st%p(i,1) = st%p(i,1) + eps
    errv = max(errv, abs((ep - em)/(2._dp*eps) - v(i)))
 enddo
 print '(a,3es12.4,a,es10.2)', '     velocity ', v, ', largest difference from dH/dp ', errv
 call checkval(errv, 0._dp, 5.e-6_dp, nfail(5), 'velocity is dH/dp on nested patches')
 call checkval(ierrmax, 0, 0, nfail(6), 'solves converged on nested patches')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_patches

!-----------------------------------------------------------------------
!+
!  Transverse-traceless projection on an isolated mesh and on two
!  levels of patches: the result has no trace, the transposed
!  projection is the transpose, and to the accuracy of the stencils
!  the result has no divergence, projecting twice changes nothing, and
!  the symmetric trace-free gradient of a smooth vector, given
!  analytically, is removed. The divergence and the change on
!  projecting twice are measured away from the edge of the mesh, where
!  the fall-off taken for the fields beyond it is not exact.
!+
!-----------------------------------------------------------------------
subroutine test_projection(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer, parameter :: n = 32, margin = 4
 character(len=*), parameter :: label(2) = (/' (isolated mesh) ', ' (nested patches)'/)
 type(admtt_t) :: st
 type(mesh_t)  :: mesh
 real(dp), allocatable :: a(:,:,:,:), b(:,:,:,:), pa(:,:,:,:)
 real(dp) :: errtrace, errdiv, erridem, errtr, errgrad, dot1, dot2, scale
 integer  :: nfail(5), im, nk, ic, lo(3,2)

 lo(:,1) = 0
 lo(:,2) = n/2
 do im = 1, 2
    nfail = 0
    mesh = mesh_t(n=n, order=4, dx=0.75_dp, xmin=(/-11.6_dp, -11.6_dp, -11.6_dp/), sigma=2._dp, periodic=.false.)
    if (im == 2) call mesh_set_patches(mesh, (/0, 1/), lo)
    call admtt_init(st, mesh, 1)
    nk = mesh_nk(mesh)
    if (allocated(a)) deallocate(a, b, pa)
    allocate(a(n,n,nk,6), b(n,n,nk,6), pa(n,n,nk,6))
    call smooth_tensor(mesh, (/0.4_dp, -0.7_dp, 0.2_dp/), 2.5_dp, .false., a)
    call smooth_tensor(mesh, (/-1.1_dp, 0.3_dp, 0.9_dp/), 3._dp, .false., b)
    ! what one application leaves, then the default
    pa = a
    st%tt_passes = 1
    call admtt_project(st, pa, 2._dp)
    scale = uncovered_max(mesh, 3, tensor_div(mesh, a), 0)
    print '(a,2es10.2)', '     divergence left by one application'//label(im)//', everywhere and away from the edge: ', &
          uncovered_max(mesh, 3, tensor_div(mesh, pa), 0)/scale, uncovered_max(mesh, 3, tensor_div(mesh, pa), margin)/scale
    st%tt_passes = 2
    pa = a
    call admtt_project(st, pa, 2._dp)
    print '(a,i4)', '     projection'//label(im)//': iterations ', st%tt_iterations
    errtrace = maxval(abs(pa(:,:,:,1) + pa(:,:,:,4) + pa(:,:,:,6)))
    print '(a,es10.2)', '     divergence left at the edge of the mesh ', uncovered_max(mesh, 3, tensor_div(mesh, pa), 0)/scale
    errdiv = uncovered_max(mesh, 3, tensor_div(mesh, pa), margin)/scale
    call checkval(errtrace, 0._dp, 1.e-13_dp, nfail(1), 'projected tensor has no trace'//label(im))
    call checkval(errdiv, 0._dp, 2.e-3_dp, nfail(2), 'projected tensor has no divergence'//label(im))
    ! projecting twice
    b = pa
    call admtt_project(st, b, 2._dp)
    erridem = 0._dp
    do ic = 1, 6
       erridem = max(erridem, uncovered_max(mesh, 1, b(:,:,:,ic:ic) - pa(:,:,:,ic:ic), margin))
    enddo
    erridem = erridem/maxval(abs(pa))
    call checkval(erridem, 0._dp, 1.e-2_dp, nfail(3), 'projection is idempotent'//label(im))
    ! transpose, with the full contraction summed over every node
    call smooth_tensor(mesh, (/-1.1_dp, 0.3_dp, 0.9_dp/), 3._dp, .false., b)
    dot1 = tensor_dot(b, pa)
    call admtt_project(st, b, 2._dp, .true.)
    dot2 = tensor_dot(b, a)
    errtr = abs(dot1 - dot2)/abs(dot1)
    print '(a,i4,a,es10.2,a,es10.2)', '     transposed: iterations ', st%tt_iterations, '; divergence left ', errdiv, &
          ', change on projecting twice ', erridem
    call checkval(errtr, 0._dp, 1.e-7_dp, nfail(4), 'transposed projection is the transpose'//label(im))
    ! a pure gradient
    call smooth_tensor(mesh, (/0.4_dp, -0.7_dp, 0.2_dp/), 2.5_dp, .true., a)
    pa = a
    call admtt_project(st, pa, 2._dp)
    errgrad = 0._dp
    do ic = 1, 6
       errgrad = max(errgrad, uncovered_max(mesh, 1, pa(:,:,:,ic:ic), 0))
    enddo
    errgrad = errgrad/maxval(abs(a))
    print '(a,es10.2)', '     largest part of a pure gradient left by the projection'//label(im)//': ', errgrad
    call checkval(errgrad, 0._dp, 5.e-3_dp, nfail(5), 'projection removes a gradient'//label(im))
    call update_test_scores(ntests, nfail, npass)
 enddo

end subroutine test_projection

!-----------------------------------------------------------------------
!+
!  Divergence of a packed tensor falling off as 1/r^2
!+
!-----------------------------------------------------------------------
function tensor_div(mesh, t) result(div)
 type(mesh_t), intent(in) :: mesh
 real(dp),     intent(in) :: t(:,:,:,:)
 real(dp) :: div(size(t,1),size(t,2),size(t,3),3)

 call tensor_divergence(mesh, t, 2._dp, .false., .false., div)

end function tensor_div

!-----------------------------------------------------------------------
!+
!  Largest magnitude of the nc components of f over the nodes that are
!  not covered by a finer patch and are at least margin nodes from the
!  edge of the root
!+
!-----------------------------------------------------------------------
function uncovered_max(mesh, nc, f, margin) result(fmax)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: nc, margin
 real(dp),     intent(in) :: f(:,:,:,:)
 real(dp) :: fmax
 logical, allocatable :: keep(:,:,:)
 integer :: ic, n

 n = mesh%n
 allocate(keep(n,n,size(f,3)))
 keep = .true.
 if (allocated(mesh%vol)) keep = mesh%vol > 0._dp
 if (margin > 0) then
    ! the root is the first patch
    keep(:margin,:,:n) = .false.; keep(n-margin+1:,:,:n) = .false.
    keep(:,:margin,:n) = .false.; keep(:,n-margin+1:,:n) = .false.
    keep(:,:,:margin)  = .false.; keep(:,:,n-margin+1:n) = .false.
 endif
 fmax = 0._dp
 do ic = 1, nc
    fmax = max(fmax, maxval(abs(f(:,:,:,ic)), mask=keep))
 enddo

end function uncovered_max

!-----------------------------------------------------------------------
!+
!  A smooth packed tensor on every node of the mesh. If gradient, the
!  symmetric trace-free gradient of the vector w_i = c_i exp(-r^2/2s^2)
!  about the point x0; otherwise six such Gaussians with different
!  amplitudes, displaced from one another.
!+
!-----------------------------------------------------------------------
subroutine smooth_tensor(mesh, x0, s, gradient, t)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: x0(3), s
 logical,      intent(in)  :: gradient
 real(dp),     intent(out) :: t(:,:,:,:)
 real(dp), parameter :: c(3) = (/1._dp, -0.6_dp, 0.8_dp/)
 real(dp), parameter :: amp(6) = (/1._dp, 0.7_dp, -0.5_dp, -0.8_dp, 0.6_dp, 0.3_dp/)
 real(dp) :: x(3), g, dw(3,3), trace
 integer  :: i, j, k, ic, l, m

 do k = 1, size(t, 3)
    do j = 1, size(t, 2)
       do i = 1, size(t, 1)
          x = mesh_node(mesh, i, j, k) - x0
          if (gradient) then
             g = exp(-0.5_dp*dot_product(x, x)/s**2)
             do m = 1, 3
                dw(:,m) = -c(m)*x*g/s**2      ! d_l w_m
             enddo
             trace = dw(1,1) + dw(2,2) + dw(3,3)
             do m = 1, 3
                do l = 1, m
                   t(i,j,k,ipack(l,m)) = 0.5_dp*(dw(l,m) + dw(m,l))
                enddo
                t(i,j,k,ipack(m,m)) = t(i,j,k,ipack(m,m)) - trace/3._dp
             enddo
          else
             do ic = 1, 6
                x = mesh_node(mesh, i, j, k) - x0 - 0.3_dp*ic*(/1._dp, -1._dp, 0.5_dp/)
                t(i,j,k,ic) = amp(ic)*exp(-0.5_dp*dot_product(x, x)/s**2)
             enddo
          endif
       enddo
    enddo
 enddo

end subroutine smooth_tensor

end module test_admtt
