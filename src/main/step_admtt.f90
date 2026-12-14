!--------------------------------------------------------------------------!
! NR code — time integration of the full particle and field system
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module step_admtt
!
! Generalised leapfrog (Leimkuhler & Reich 2005) for the Hamiltonian of
! hamiltonian_admtt, which is not separable in either the particle or
! the field variables: the momenta (p, pim) take an implicit half kick,
! the coordinates (x, h) an implicit trapezoidal drift and the momenta
! an explicit half kick. Every evaluation of the derivatives solves the
! constraints and the lapse and shift.
!
! Floating mesh. On a mesh fixed in space the discrete Hamiltonian H_d
! is not invariant under translations, so the total momentum of
! particles and field is not conserved. After a call to admtt_float the
! mesh origin follows the point X = sum_a w_a x_a (sum_a w_a = 1), the
! node values (h, pim) are the field in the frame of the mesh, and the
! momenta held in st%p are those conjugate to the positions in that
! frame, p'_a = p_a + w_a P_f, with P_f = -sum pim.D h dV the momentum
! of the field. The Hamiltonian is
!
!    H'(x, p', h, pim) = H_d[mesh at X(x)](x, p' - w P_f(h, pim), h, pim) ,
!
! which depends on the positions only through x_a - X: it is exactly
! invariant under a common translation, so sum_a p'_a, the total
! momentum, is conserved to round-off, while the forces remain exact
! derivatives of one Hamiltonian. Its derivatives follow from those of
! H_d: with F_a the force at a fixed mesh and V = sum_a w_a dx_a/dt,
!
!    dp'_a/dt = F_a - w_a sum_b F_b ,
!    dh/dt   -> dh/dt   + V.D h ,   dpim/dt -> dpim/dt + V.D pim ,
!
! the last two being the advection of the field through the moving
! mesh. The errors of the mesh remain in the relative motion only.
!
! :References: Leimkuhler & Reich (2005); Liptai & Price (2019), MNRAS 485, 819
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, hamiltonian_admtt
!
 use kinds,             only: dp
 use mesh_fd,           only: mesh_gradient, mesh_nk
 use hamiltonian_admtt, only: admtt_t, admtt_solve, admtt_derivs, admtt_field_momentum, admtt_bowen_york
 implicit none

 ! time derivatives of the state
 type rates_t
    real(dp), allocatable :: x(:,:), p(:,:), h(:,:,:,:), pim(:,:,:,:)
 end type rates_t

 public :: admtt_step, admtt_relax, admtt_float, admtt_evaluate, admtt_set_velocity, rates_t

 private

contains

!-----------------------------------------------------------------------
!+
!  Solve for the dependent fields and return the time derivatives
!+
!-----------------------------------------------------------------------
subroutine evaluate(st, r, ierr)
 type(admtt_t), intent(inout) :: st
 type(rates_t), intent(inout) :: r
 integer,       intent(inout) :: ierr
 integer :: ierr1

 call admtt_solve(st, ierr1)
 ierr = max(ierr, ierr1)
 call admtt_derivs(st, r%x, r%p, r%h, r%pim)

end subroutine evaluate

!-----------------------------------------------------------------------
!+
!  Tie the mesh to the point sum_a w_a x_a (the weights are normalised
!  here) from the present state on. On entry st%p holds the momenta of
!  the particles on the fixed mesh; on exit, and from then on, those
!  conjugate to the positions in the frame of the mesh, whose sum is the
!  total momentum of particles and field.
!+
!-----------------------------------------------------------------------
subroutine admtt_float(st, w)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: w(st%nb)

 st%wfloat = w/sum(w)
 st%xfloat = st%mesh%xmin - matmul(st%x, st%wfloat)
 call shift_momenta(st, 1._dp)

end subroutine admtt_float

!-----------------------------------------------------------------------
!+
!  Add sgn w_a P_f to the momentum of each particle, P_f being the
!  momentum of the field
!+
!-----------------------------------------------------------------------
subroutine shift_momenta(st, sgn)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: sgn
 real(dp) :: pf(3), jf(3)
 integer  :: a

 call admtt_field_momentum(st, pf, jf)
 do a = 1, st%nb
    st%p(:,a) = st%p(:,a) + sgn*st%wfloat(a)*pf
 enddo

end subroutine shift_momenta

!-----------------------------------------------------------------------
!+
!  Add v.D f to the rate dfdt of each component of the tensor field f
!+
!-----------------------------------------------------------------------
subroutine advect(st, v, f, dfdt)
 type(admtt_t), intent(in)    :: st
 real(dp),      intent(in)    :: v(3), f(:,:,:,:)
 real(dp),      intent(inout) :: dfdt(:,:,:,:)
 real(dp), allocatable :: df(:,:,:)
 integer :: ic, c

 allocate(df(st%mesh%n, st%mesh%n, mesh_nk(st%mesh)))
 do ic = 1, 6
    do c = 1, 3
       call mesh_gradient(st%mesh, f(:,:,:,ic), c, df)
       dfdt(:,:,:,ic) = dfdt(:,:,:,ic) + v(c)*df
    enddo
 enddo

end subroutine advect

!-----------------------------------------------------------------------
!+
!  Solve for the dependent fields and return the time derivatives of
!  the state, in the frame of the mesh if it follows the particles
!  (allocates r if needed)
!+
!-----------------------------------------------------------------------
subroutine admtt_evaluate(st, r, ierr)
 type(admtt_t), intent(inout) :: st
 type(rates_t), intent(inout) :: r
 integer,       intent(inout) :: ierr
 real(dp) :: pcan(3,st%nb), v(3), ftot(3)
 integer  :: n, a, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 if (.not.allocated(r%x)) allocate(r%x(3,st%nb), r%p(3,st%nb), r%h(n,n,nk,6), r%pim(n,n,nk,6))
 if (.not.allocated(st%wfloat)) then
    call evaluate(st, r, ierr)
    return
 endif
 ! place the mesh, and evaluate with the momenta of the particles alone
 st%mesh%xmin = st%xfloat + matmul(st%x, st%wfloat)
 pcan = st%p
 call shift_momenta(st, -1._dp)
 call evaluate(st, r, ierr)
 st%p = pcan
 ! moving a particle moves the mesh: the net force is shared out by weight
 ftot = sum(r%p, dim=2)
 do a = 1, st%nb
    r%p(:,a) = r%p(:,a) - st%wfloat(a)*ftot
 enddo
 if (st%freeze_field) return
 ! the field is advected through the mesh at the velocity of the mesh
 v = matmul(r%x, st%wfloat)
 call advect(st, v, st%h, r%h)
 call advect(st, v, st%pim, r%pim)

end subroutine admtt_evaluate

!-----------------------------------------------------------------------
!+
!  Size of the change between two iterates of a particle array and a
!  field, each relative to its own magnitude
!+
!-----------------------------------------------------------------------
pure function change(a, a0, f, f0) result(err)
 real(dp), intent(in) :: a(:,:), a0(:,:), f(:,:,:,:), f0(:,:,:,:)
 real(dp) :: err

 err = max(maxval(abs(a - a0))/(maxval(abs(a)) + tiny(1._dp)), &
           sqrt(sum((f - f0)**2)/(sum(f**2) + tiny(1._dp))))

end function change

!-----------------------------------------------------------------------
!+
!  One step dt. The implicit stages are iterated until successive
!  iterates differ by less than the relative tolerance tol, at most
!  maxit times; ierr /= 0 if they or the elliptic solves did not
!  converge. r holds the time derivatives from the end of the previous
!  step, which start the iteration of the first stage; it is allocated
!  and evaluated here if it is not allocated on entry.
!
!  Each stage accepts the derivatives evaluated at its last iterate,
!  which differs from the converged state by less than tol, so a step
!  costs one evaluation per iteration and none besides. With
!  st%tol_factor > 0 the elliptic solves of each iteration are only as
!  accurate as the iterate they are evaluated at (see stage_tolerance).
!+
!-----------------------------------------------------------------------
subroutine admtt_step(st, dt, tol, maxit, r, ierr)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: dt, tol
 integer,       intent(in)    :: maxit
 type(rates_t), intent(inout) :: r
 integer,       intent(out)   :: ierr
 type(rates_t) :: r0
 real(dp), allocatable :: a0(:,:), aold(:,:), f0(:,:,:,:), fold(:,:,:,:)
 real(dp) :: err, tolsolve
 integer  :: n, nb, its, nk
 logical  :: converged

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 nb = st%nb
 ierr = 0
 tolsolve = st%tol
 if (.not.allocated(r%x)) call admtt_evaluate(st, r, ierr)
 allocate(a0(3,nb), aold(3,nb), f0(n,n,nk,6), fold(n,n,nk,6))

 ! half kick, with the forces at the updated momenta
 a0 = st%p
 f0 = st%pim
 st%p   = a0 + 0.5_dp*dt*r%p
 st%pim = f0 + 0.5_dp*dt*r%pim
 converged = .false.
 err = 1._dp
 do its = 1, maxit
    st%tol = stage_tolerance(st, tolsolve, err)
    call admtt_evaluate(st, r, ierr)
    aold   = st%p
    fold   = st%pim
    st%p   = a0 + 0.5_dp*dt*r%p
    st%pim = f0 + 0.5_dp*dt*r%pim
    err    = change(st%p, aold, st%pim, fold)
    if (err < tol) then
       converged = .true.
       exit
    endif
 enddo
 if (.not.converged) ierr = max(ierr, 1)

 ! drift by the trapezoidal rule
 r0 = r
 a0 = st%x
 f0 = st%h
 st%x = a0 + dt*r0%x
 st%h = f0 + dt*r0%h
 converged = .false.
 err = 1._dp
 do its = 1, maxit
    st%tol = stage_tolerance(st, tolsolve, err)
    call admtt_evaluate(st, r, ierr)
    aold = st%x
    fold = st%h
    st%x = a0 + 0.5_dp*dt*(r0%x + r%x)
    st%h = f0 + 0.5_dp*dt*(r0%h + r%h)
    err  = change(st%x, aold, st%h, fold)
    if (err < tol) then
       converged = .true.
       exit
    endif
 enddo
 if (.not.converged) ierr = max(ierr, 1)

 ! half kick with the forces at the new coordinates
 st%p   = st%p   + 0.5_dp*dt*r%p
 st%pim = st%pim + 0.5_dp*dt*r%pim
 st%tol = tolsolve
 deallocate(a0, aold, f0, fold)

end subroutine admtt_step

!-----------------------------------------------------------------------
!+
!  Tolerance of the elliptic solves for the next iteration of an
!  implicit stage, given the tolerance tol asked for and the relative
!  change err of the last iterate: tol itself, or with st%tol_factor > 0
!  that factor times err, between tol and loosest
!+
!-----------------------------------------------------------------------
pure real(dp) function stage_tolerance(st, tol, err)
 type(admtt_t), intent(in) :: st
 real(dp),      intent(in) :: tol, err
 real(dp), parameter :: loosest = 1.e-5_dp

 stage_tolerance = tol
 if (st%tol_factor > 0._dp) stage_tolerance = max(tol, min(st%tol_factor*err, loosest))

end function stage_tolerance

!-----------------------------------------------------------------------
!+
!  Largest rate of change of the field outside the masks of the trumpets
!+
!-----------------------------------------------------------------------
real(dp) function field_rate(st, r)
 type(admtt_t), intent(in) :: st
 type(rates_t), intent(in) :: r
 integer :: c

 field_rate = 0._dp
 do c = 1, 6
    field_rate = max(field_rate, maxval(abs(r%h(:,:,:,c))*st%mask), maxval(abs(r%pim(:,:,:,c))*st%mask))
 enddo

end function field_rate

!-----------------------------------------------------------------------
!+
!  Relax the field (h, pim) to a stationary point of H with the
!  particles held fixed, by damped field dynamics
!
!     dpim/dt = -dH/dh - gam dH/dpim,   dh/dt = dH/dpim,
!
!  along which dH/dt = -gam |dH/dpim|^2, integrated by symplectic Euler
!  with step dt. Two black holes start with no field, which is far from
!  the field their mutual attraction sets up near each horizon; this
!  gives that field instead. The state reached is static, so it lags
!  behind particles that move.
!
!  Stops when the largest rate of the field outside the masks falls
!  below tol (res on exit) or after maxit steps (its on exit); ierr /= 0
!  if an elliptic solve did not converge.
!+
!-----------------------------------------------------------------------
subroutine admtt_relax(st, dt, gam, tol, maxit, its, res, ierr)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: dt, gam, tol
 integer,       intent(in)    :: maxit
 integer,       intent(out)   :: its, ierr
 real(dp),      intent(out)   :: res
 type(rates_t) :: r
 integer :: n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 allocate(r%x(3,st%nb), r%p(3,st%nb), r%h(n,n,nk,6), r%pim(n,n,nk,6))
 ierr = 0
 do its = 0, maxit
    call evaluate(st, r, ierr)
    res = field_rate(st, r)
    if (res < tol .or. its == maxit) exit
    st%pim = st%pim + dt*(r%pim - gam*r%h)
    call evaluate(st, r, ierr)
    st%h = st%h + dt*r%h
 enddo

end subroutine admtt_relax

!-----------------------------------------------------------------------
!+
!  Find the momenta for which the particles have the coordinate
!  velocities v, i.e. solve dH/dp = v. Zero momentum is not rest: a
!  particle with p = 0 moves at minus the shift, which for a trumpet
!  does not vanish at the puncture of its companion.
!
!  Broyden's method on the 3 nb unknowns, starting from st%p (or from
!  m v if st%p is zero) with the inverse Jacobian diag(m). With
!  bowen_york the field momentum is reset from the momenta of the holes
!  at every iteration (initial data with h = 0); otherwise the field is
!  left as it is. On exit the dependent fields in st are those of the
!  final momenta, res is the largest velocity error and its the number
!  of iterations; ierr /= 0 if an elliptic solve did not converge or
!  the tolerance was not reached. Call before admtt_float.
!+
!-----------------------------------------------------------------------
subroutine admtt_set_velocity(st, v, bowen_york, tol, maxit, its, res, ierr)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: v(3,st%nb), tol
 logical,       intent(in)    :: bowen_york
 integer,       intent(in)    :: maxit
 integer,       intent(out)   :: its, ierr
 real(dp),      intent(out)   :: res
 type(rates_t) :: r
 real(dp) :: b(3*st%nb,3*st%nb), s(3*st%nb), y(3*st%nb), f(3*st%nb), fold(3*st%nb), by(3*st%nb)
 integer  :: n, nu, a, i, nk

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 nu = 3*st%nb
 allocate(r%x(3,st%nb), r%p(3,st%nb), r%h(n,n,nk,6), r%pim(n,n,nk,6))
 b = 0._dp
 do a = 1, st%nb
    do i = 3*a - 2, 3*a
       b(i,i) = st%m(a)
    enddo
    if (all(st%p == 0._dp)) st%p(:,a) = st%m(a)*v(:,a)
 enddo
 ierr = 0
 s = 0._dp; fold = 0._dp
 do its = 0, maxit
    if (bowen_york) then
       call admtt_solve(st, ierr)
       call admtt_bowen_york(st)
    endif
    call evaluate(st, r, ierr)
    f   = reshape(v - r%x, (/nu/))
    res = maxval(abs(f))
    if (res < tol .or. its == maxit) exit
    if (its > 0) then
       ! rank-one update of the inverse Jacobian of the velocity, from
       ! the change y of the velocity over the last step s in momentum
       y  = fold - f
       by = matmul(b, y)
       b  = b + spread(s - by, 2, nu)*spread(matmul(s, b), 1, nu)/dot_product(s, by)
    endif
    s    = matmul(b, f)
    fold = f
    st%p = st%p + reshape(s, (/3, st%nb/))
 enddo
 if (res >= tol) ierr = max(ierr, 1)

end subroutine admtt_set_velocity

end module step_admtt
