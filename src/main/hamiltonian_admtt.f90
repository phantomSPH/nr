!--------------------------------------------------------------------------!
! NR code — reduced ADM Hamiltonian in the ADM-TT gauge, without approximation
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module hamiltonian_admtt
!
! The Hamiltonian of particles and the transverse-traceless field with
! the constraints solved on the mesh (G = c = 1). The spatial metric and
! the momentum are
!
!   g_ij = Psi^4 delta_ij + h_ij ,   pi^ij = (LV)^ij + pim^ij ,
!
! with h and pim the transverse-traceless free data and (LV) the flat
! conformal Killing form of V. Psi and V solve the Hamiltonian and
! momentum constraints, and the Hamiltonian is the energy
!
!   H = sum H_0 dV ,
!
! the volume integral of the Hamiltonian constraint density, which for
! an isolated system is the surface integral -(1/2 pi) oint grad Psi.
! Its derivatives are those of
!
!   W = sum (N H - N^i H_i) dV + sum_a [ N E_a - N^i p_ai ]
!
! at fixed Psi and V, where the lapse N and shift N^i solve the transpose
! of the linearised constraint equations. The constraints and their
! Jacobian with respect to the metric, the momentum and their derivatives
! come from a generated kernel. The Jacobian at each mesh point is stored:
! it gives the linearised constraints for Newton's method and, transposed,
! every derivative of W, so the kernel is evaluated a few times per solve
! and the forces are exact gradients of the discrete Hamiltonian.
!
! A body is either a cloud, a Gaussian (or B-spline) particle whose
! whole field is on the mesh, or a hole, whose conformal factor has the
! singular part alpha/2r. That part is split by range: the long-range
! part is the potential of a Gaussian cloud and stays on the mesh, the
! short-range part alpha erfc(r/sqrt(2) s)/2r and its derivatives are
! added analytically to the inputs of the kernel. A hole has no matter
! terms. Its charge alpha is an unknown, fixed by the condition that the
! mass of the hole, alpha times the conformal factor at the hole without
! the hole's own singular part, is the given constant m; the multiplier
! of that condition is the counterpart of the lapse at a particle of the
! skeleton Hamiltonian. A hole may instead be a trumpet (st%trumpet):
! its singular parts are those of the maximal trumpet slice, fixed by
! its mass with no charge, and the lapse then vanishes at the puncture.
! Its conformal factor is that of a trumpet in a background conformal
! factor q, q Psi_tr(q^2 r), which is the same geometry; the scale q is
! an unknown fixed by the condition that the rest of the conformal
! factor is one at the hole, so that the response of the hole to its
! surroundings is analytic and not a cusp on the mesh (st%trumpet_scale). The analytic momentum of a trumpet, ~1/r, cannot be
! projected on the mesh near the hole, so it is left out of the
! transverse-traceless projection within a few mesh spacings of it (the
! fraction chi); the transverse-traceless part neglected there lies
! inside the horizon. Inside the horizon of a trumpet the transverse-
! traceless field is also removed: h and pim enter the metric and the
! momentum multiplied by a mask M, zero near each trumpet and one beyond
! 0.75 m of it, whose dependence on the positions of the holes enters
! their forces. Near the puncture the metric grows as r^-2 and the
! coupling of the field to it cannot be resolved by the mesh; outside
! the horizon nothing propagates from there, so the mask is the
! counterpart of excision. The field left inside the mask would feel no
! restoring force and drift without bound, so the Hamiltonian has the
! further term
!
!   H_c = (1/2) sum c [ 16 pi pim.pim + h.h/(16 pi) ] dV ,
!   c = kappa sum_a b_a/m_a ,
!
! with b_a the horizon mask of trumpet a: inside each horizon the field
! is an oscillator of frequency kappa/m, stiff enough that the drive left
! by the mesh at the nodes where the mask falls moves it little (the
! time step must stay below 2m/kappa). Wormholes and trumpets cannot be mixed. The
! momentum of a hole enters through the Bowen-York tensor, of which a short-range part with compact support
! is analytic (puncture_fields) and the rest is the response of the mesh
! to a smooth source; the mass held fixed is the irreducible mass to
! second order in the momentum. Holes need Gaussian particles
! (mesh%sigma > 0).
!
! The Hamiltonian constraint is quadratic in the momentum, so for a
! trumpet it holds the product of the trumpet momentum with the
! Bowen-York momentum of the same hole, ~ r^-5 and odd about the hole:
! its integral vanishes, but its sum over the nodes does not, and gives
! a hole with no momentum a velocity that depends on its position in a
! cell (0.05 for m/dx of 0.5 to 1). That product, with the conformal
! factor of the hole alone as weight (which keeps it odd), is taken out
! of the constraint (st%remove_own_cross).
!
! The momentum constraint is H_i = 2 q_i - d_i g_jk pi^jk with
! q_i = d_k (g_ij pi^jk). For the field momentum pim the divergence is
! the mesh gradient of the product g pim,
! so that by summation by parts its coupling to the shift is
! P^jk (L_N g)_jk with mesh derivatives of the shift: the field is then
! driven by the full rate of change of the metric, which vanishes for a
! stationary hole, and not by a remainder that the projector annihilates
! only in the continuum. The parts in V and in the analytic momentum keep
! compact and analytic derivatives.
!
! The mesh is periodic. With pi^ii = 0 the mean of the Hamiltonian
! constraint cannot vanish on a torus, so the constraints are imposed on
! every Fourier mode except the mean, and Psi - 1, V, N - 1 and N^i have
! zero mean: the relativistic counterpart of subtracting the mean density
! in periodic Newtonian gravity. The isolated system is recovered as the
! box grows.
!
! The mesh may instead be isolated (mesh%periodic false): Psi - 1, V
! and h fall off as 1/r beyond it and g pim as 1/r^2 (mesh_fd), nothing
! is done to the means, and the elliptic operators are preconditioned by
! multigrid cycles of the flat Laplacian with that fall-off
! (elliptic_amr). The derivatives are then no longer antisymmetric, and
! the transposed operators use the transposes of the stencils, so the
! forces remain exact gradients. With every constraint imposed the sum
! of the Hamiltonian constraint vanishes, and the Hamiltonian is instead
! the ADM energy, the coefficient M of Psi -> 1 + M/2r, as the flux of
! the part psi of Psi that is on the mesh,
!
!   H = -sum c . D2 (4 psi delta) dV ,
!
! with c the coefficients of the second derivatives of the metric in the
! constraint about flat space and D2 the stencils: the sum telescopes to
! the nodes at the edge of the mesh, where psi is harmonic, so it does
! not depend on where the edge is (the flux of the metric itself does,
! through the energy of the field beyond the edge). Its derivative with
! respect to psi is the source of the transposed problem for the lapse
! and shift, in place of the value 1 of the lapse at infinity. No
! fall-off is imposed on the lapse and shift: the transposed stencils
! make them vanish just beyond the edge wherever they are coupled by
! first derivatives, an error of order (r/L)^3 for the shift at radius r
! on a mesh of half-width L. The transverse-traceless projection is done
! in real space (tt_projection): the trace is removed and then the
! symmetric trace-free gradient of a vector, found by a preconditioned
! Krylov solve, that has the same divergence to the order of the
! stencils. The result has no trace, and no divergence to that order.
! The operation is not symmetric where the gradient is not
! antisymmetric (the edge of the mesh and the edges of patches), so the
! energy is conserved by the field equations only to the accuracy of
! the stencils.
!
! An isolated mesh may be a set of nested patches (mesh_fd), the
! fields of all patches stacked along the third index. The constraints
! are imposed at the nodes that are not covered by a finer patch, and
! the unknowns live there; W is the sum over those nodes of the
! multipliers times the constraints per unit volume of a cell of the
! root, so the multipliers st%lam are the lapse and shift times the
! volume of the cell of each node in that unit (mesh%vol), and vanish
! at covered nodes. Bodies are Gaussians of a given width
! (st%width): their densities are sampled at every node, and the
! fields at a body are averages on one patch (particle_mesh). The
! rates of h and pim are the derivatives of the Hamiltonian per unit
! volume, projected. The preconditioner runs the multigrid cycles on a
! hierarchy of blocks with the same nodes.
!
! :References: Schaefer & Jaranowski (2018), Living Rev. Relativ. 21, 7;
!   Brandt & Bruegmann (1997), Phys. Rev. Lett. 78, 3606;
!   notes D1, D2, D7 (nrsph repository, docs/)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, tt_projection, particle_mesh, krylov,
!   admtt_c, puncture_fields, mesh_base, amr_hierarchy, elliptic_amr
!
 use kinds,             only: dp
 use mesh_fd,           only: mesh_t, mesh_gradient, mesh_gradient_adjoint, mesh_laplacian, mesh_second, &
                              mesh_nk, mesh_node, mesh_finest, mesh_weight, mesh_restrict, mesh_restrict_transpose
 use tt_projection,     only: tt_project, poisson_periodic_pair, ipack, wpack, remove_trace, symmetric_gradient, &
                              tensor_divergence, longitudinal_operator
 use particle_mesh,     only: deposit, interpolate
 use krylov,            only: gmres
 use mesh_base,         only: bc_outgoing
 use amr_hierarchy,     only: amr_grid, amr_init, amr_build_from_blocks
 use elliptic_amr,      only: elliptic_t, elliptic_solve, ell_u, ell_rhs, ell_coef, ell_nvar, ell_falloff
 use admtt_c,           only: admtt_constraints, admtt_jacobian, ninput
 use puncture_fields,   only: hole_tables_t, hole_tables, hole_momentum_field, short_range, radial_derivs, &
                              trumpet_scaled, trumpet_range, trumpet_kappa, trumpet_momentum_field, &
                              exclusion_profile, exclusion_range, horizon_mask, horizon_mask_range, &
                              own_cross_term
 implicit none

 real(dp), parameter :: pi = 3.1415926535897932384626433832795_dp
 real(dp), parameter :: power_h = 1._dp, power_pim = 2._dp   ! fall-off of h and pim beyond an isolated mesh
 ! fall-off taken for the rates of the field when they are projected:
 ! the vector of the longitudinal part falls off one power more slowly,
 ! and its solve needs it to fall off
 real(dp), parameter :: power_rate = 2._dp
 real(dp), parameter :: kfilter_max = 2._dp/3._dp   ! largest band of h and pim, as a fraction of Nyquist
 real(dp), parameter :: cutoff = 8._dp               ! range of the short-range field of a hole, in units of its width
 real(dp), parameter :: fourpi4 = 16._dp*pi           ! scale of pim relative to h in the field energy
 real(dp), parameter :: confine_freq = 10._dp         ! frequency of the field inside a trumpet, in units of 1/m

 type admtt_t
    type(mesh_t) :: mesh
    integer  :: nb = 0                 ! number of particles
    real(dp) :: tol = 1.e-11_dp        ! tolerance of the elliptic solves
    integer  :: maxit = 400            ! most Krylov iterations per solve
    ! if positive, the elliptic solves inside an implicit stage of a time
    ! step are converged only to tol_factor times the change of the last
    ! iterate of that stage (and never more tightly than tol)
    real(dp) :: tol_factor = 0._dp
    logical  :: freeze_field = .false. ! hold h and pim fixed: only the bodies evolve
    logical  :: verbose = .false.      ! report the convergence of the solves
    ! width of the short-range fields of trumpets in mesh spacings: the
    ! force on a trumpet at rest from its position within a cell is 0.04 at
    ! two spacings but 3e-3 at four (m/dx = 4 and 8 alike); their range is
    ! five widths, which half the box must exceed
    real(dp) :: trumpet_cells = 4._dp
    ! give each trumpet a scale q as an unknown: its singular conformal
    ! factor is that of a trumpet in a background conformal factor q,
    ! with q fixed by the mesh part of Psi vanishing at the hole
    logical  :: trumpet_scale = .true.
    ! take the product of the trumpet and Bowen-York momenta of the same
    ! hole out of the Hamiltonian constraint (see own_cross_term)
    logical  :: remove_own_cross = .true.
    integer  :: ncalls(2) = 0          ! applications so far of the linearised constraints and of their transpose
    ! free data: particles (rest mass, position, canonical momentum) and field
    real(dp), allocatable :: m(:), x(:,:), p(:,:)
    ! width of each body as a Gaussian on a mesh of nested patches, a
    ! length; if not positive, mesh%sigma times the finest spacing for
    ! a hole and times the spacing of the root for a cloud
    real(dp), allocatable :: width(:)
    logical,  allocatable :: hole(:)     ! true for a body carried as a puncture
    logical,  allocatable :: trumpet(:)  ! true for a puncture with the singular parts of a trumpet
    ! holes: unknown of the singular part (charge of a wormhole, scale of a
    ! trumpet), multiplier of its condition (per unit volume), conformal factor at the hole without its own singular part
    ! and gradient of the mesh part of that
    real(dp), allocatable :: alpha(:), mu(:), preg(:), dureg(:,:)
    ! derivatives of the mass condition with respect to the regular conformal
    ! factor and to q = g_reg^ij p_i p_j, the contravariant momentum in the
    ! regular metric, and the gradient of h at the hole
    real(dp), allocatable :: cpsi(:), cq(:), pup(:,:), dhreg(:,:,:)
    ! short-range momentum tensor X (packed) and smooth source of all the holes
    real(dp), allocatable :: xs(:,:,:,:), rs(:,:,:,:)
    logical :: anymom = .false.          ! true if any hole has momentum
    type(hole_tables_t) :: tab           ! radial functions of the momentum field
    real(dp), allocatable :: h(:,:,:,:), pim(:,:,:,:)
    ! solved fields: psi = Psi - 1 - (singular part), V^i, and lam = (N, N^i)
    real(dp), allocatable :: psi(:,:,:), v(:,:,:,:), lam(:,:,:,:)
    ! metric with its derivatives, momentum pi^ij, divergence dv of the
    ! momentum other than its free part pp, and q_i = d_k (g_ij pi^jk)
    real(dp), allocatable :: g(:,:,:,:), dg(:,:,:,:,:), d2g(:,:,:,:,:), mom(:,:,:,:), dv(:,:,:,:)
    real(dp), allocatable :: pp(:,:,:,:), q(:,:,:,:)
    ! coefficient in W of the analytic momentum of the holes (full tensor),
    ! the projection of the coefficient of pi, and the fraction chi of the
    ! analytic momentum left out of the projection
    real(dp), allocatable :: cps(:,:,:,:), lcps(:,:,:,:), chi(:,:,:)
    ! mask of the transverse-traceless field: zero inside the trumpets
    real(dp), allocatable :: mask(:,:,:)
    ! derivative of the Hamiltonian constraint with respect to the scale of
    ! each trumpet through the product taken out of it
    real(dp), allocatable :: dsq(:,:,:,:)
    real(dp) :: energy = 0._dp           ! the Hamiltonian of the solved state
    ! mesh that follows the particles (see step_admtt): weights of the
    ! particles in the point the mesh is tied to, and the mesh origin
    ! relative to that point. Not allocated for a mesh fixed in space.
    real(dp), allocatable :: wfloat(:)
    real(dp) :: xfloat(3) = 0._dp
    ! short-range singular part of Psi with its gradient and second derivatives,
    ! and the full Psi with its gradient and second derivatives
    real(dp), allocatable :: ps(:,:,:), dps(:,:,:,:), d2ps(:,:,:,:)
    real(dp), allocatable :: pf(:,:,:), dpf(:,:,:,:), d2pf(:,:,:,:)
    ! derivatives of W with respect to Psi, its gradient and second derivatives
    real(dp), allocatable :: a0(:,:,:), a1(:,:,:,:), a2(:,:,:,:)
    ! Jacobian of the constraints with respect to the kernel inputs at each point,
    ! stored as jac(i,a,q,j,k) for constraint a and input q so that a row of the
    ! mesh is contiguous
    real(dp), allocatable :: jac(:,:,:,:,:)
    ! work space, kept between calls: perturbations of, or derivatives with
    ! respect to, the metric derivatives and the momentum divergence, and
    ! scratch fields
    real(dp), allocatable :: wdg(:,:,:,:,:), wd2g(:,:,:,:,:), wdv(:,:,:,:)
    real(dp), allocatable :: w1(:,:,:,:), w4(:,:,:,:,:), w6(:,:,:,:,:)
    real(dp), allocatable :: wq(:,:,:,:), de(:,:,:,:,:), wt(:,:,:,:,:), wp(:,:,:,:)
    ! coefficients of the second derivatives of the metric in the
    ! Hamiltonian constraint about flat space
    real(dp) :: cflat(6,6) = 0._dp
    ! multigrid preconditioner of an isolated mesh
    type(amr_grid)   :: mg
    type(elliptic_t) :: ell
    integer  :: precond_cycles = 2     ! multigrid cycles per application of the preconditioner
    ! transposed preconditioner on nested patches: multigrid solves, each
    ! followed by this many Jacobi sweeps on the transposed stencils
    integer  :: precond_passes = 2, precond_sweeps = 8
    ! transverse-traceless projection on an isolated mesh: tolerance of
    ! the solves for the longitudinal part, iterations they took last, and
    ! the fall-off, kind and work space of the solve in progress
    real(dp) :: tt_tol = 1.e-10_dp
    integer  :: tt_passes = 2          ! times the projection is applied: each leaves less divergence
    integer  :: tt_iterations = 0
    real(dp) :: tt_power = 1._dp
    logical  :: tt_transposed = .false.
    real(dp), allocatable :: tv(:,:,:,:,:), tw(:,:,:,:)
 end type admtt_t

 public :: project
 public :: admtt_t, admtt_init, admtt_solve, admtt_energy, admtt_derivs
 public :: admtt_residual, admtt_transpose, admtt_linearised, admtt_set_jacobian, admtt_hole_residual
 public :: admtt_bowen_york, admtt_field_momentum

 private

 ! fall-off beyond an isolated mesh of the gradient of h and of g pim
 real(dp), parameter :: fall_dh = 2._dp, fall_gp = 2._dp

contains

!-----------------------------------------------------------------------
!+
!  Allocate the state for nb particles on the given mesh: flat space,
!  no field, unit lapse
!+
!-----------------------------------------------------------------------
subroutine admtt_init(st, mesh, nb)
 type(admtt_t), intent(out) :: st
 type(mesh_t),  intent(in)  :: mesh
 integer,       intent(in)  :: nb
 integer :: n, nk

 n  = mesh%n
 nk = mesh_nk(mesh)
 nk = mesh_nk(mesh)
 st%mesh = mesh
 ! the field must be band-limited: the gradient stencil gives no restoring
 ! force to oscillations near the mesh scale, which the particles excite
 st%mesh%kfilter = min(mesh%kfilter, kfilter_max)
 st%nb   = nb
 allocate(st%m(nb), st%x(3,nb), st%p(3,nb), st%hole(nb), st%trumpet(nb), st%h(n,n,nk,6), st%pim(n,n,nk,6))
 allocate(st%ps(n,n,nk), st%dps(n,n,nk,3), st%d2ps(n,n,nk,6), st%pf(n,n,nk), st%dpf(n,n,nk,3), st%d2pf(n,n,nk,6))
 allocate(st%a0(n,n,nk), st%a1(n,n,nk,3), st%a2(n,n,nk,6))
 allocate(st%alpha(nb), st%mu(nb), st%preg(nb), st%dureg(3,nb), st%width(nb))
 st%width = 0._dp
 allocate(st%cpsi(nb), st%cq(nb), st%pup(3,nb), st%dhreg(3,6,nb), st%xs(n,n,nk,6), st%rs(n,n,nk,3))
 st%cpsi = 0._dp; st%cq = 0._dp; st%pup = 0._dp; st%dhreg = 0._dp
 st%xs = 0._dp; st%rs = 0._dp
 call hole_tables(split_width(st%mesh, .false., 0._dp), st%tab)
 st%hole    = .false.
 st%trumpet = .false.
 st%alpha = 0._dp; st%mu = 0._dp; st%preg = 1._dp; st%dureg = 0._dp
 st%pf   = 1._dp
 allocate(st%psi(n,n,nk), st%v(n,n,nk,3), st%lam(n,n,nk,4))
 allocate(st%g(n,n,nk,6), st%dg(n,n,nk,6,3), st%d2g(n,n,nk,6,6), st%mom(n,n,nk,6), st%dv(n,n,nk,3))
 allocate(st%wdg(n,n,nk,6,3), st%wd2g(n,n,nk,6,6), st%wdv(n,n,nk,3), st%jac(n,4,ninput,n,nk))
 allocate(st%w1(n,n,nk,3), st%w4(n,n,nk,4,2), st%w6(n,n,nk,6,5), st%wp(n,n,nk,4))
 allocate(st%pp(n,n,nk,6), st%q(n,n,nk,3), st%cps(n,n,nk,6), st%wq(n,n,nk,3), st%de(n,n,nk,3,3), st%wt(n,n,nk,6,2))
 allocate(st%lcps(n,n,nk,6), st%chi(n,n,nk), st%mask(n,n,nk), st%dsq(n,n,nk,nb))
 st%dsq = 0._dp
 st%mask = 1._dp
 st%pp = 0._dp; st%q = 0._dp; st%cps = 0._dp; st%lcps = 0._dp; st%chi = 0._dp
 st%wdg = 0._dp; st%wd2g = 0._dp; st%wdv = 0._dp
 st%m = 0._dp; st%x = 0._dp; st%p = 0._dp
 st%h = 0._dp; st%pim = 0._dp
 st%psi = 0._dp; st%v = 0._dp
 st%lam = 0._dp
 st%lam(:,:,:,1) = 1._dp
 call flat_coefficients(st%cflat)

end subroutine admtt_init

!-----------------------------------------------------------------------
!+
!  Coefficients c(ic,kl) of the second derivative kl of metric
!  component ic (both packed) in the Hamiltonian constraint density
!  linearised about flat space
!+
!-----------------------------------------------------------------------
subroutine flat_coefficients(c)
 real(dp), intent(out) :: c(6,6)
 real(dp) :: z(ninput), ji(4,ninput)
 integer  :: ic, l

 z = 0._dp
 z((/1, 4, 6/)) = 1._dp
 call admtt_jacobian(z(1:6), z(7:24), z(25:60), z(61:63), z(64:69), ji)
 do l = 1, 6
    do ic = 1, 6
       c(ic,l) = ji(1, 18 + 6*l + ic)
    enddo
 enddo

end subroutine flat_coefficients

!-----------------------------------------------------------------------
!+
!  The Hamiltonian on an isolated mesh, -sum c . D2 (4 psi delta) dV
!  for the psi in st, and minus its derivative with respect to psi at
!  each node per unit volume: the source of the transposed problem for
!  the lapse. On nested patches the sum is over the root, with the
!  values of the finer patches where they cover it, so that it is
!  still the flux through the edge.
!+
!-----------------------------------------------------------------------
subroutine isolated_energy(st, energy, source)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(out)   :: energy, source(:,:,:)
 integer :: k, l, m

 source = 0._dp
 st%w1(:,:,:,3) = 0._dp
 st%w1(:,:,1:st%mesh%n,3) = 1._dp
 do k = 1, 3
    do l = k, 3
       ! the transposed stencil on a constant is its weight in the sum
       call mesh_second(st%mesh, st%w1(:,:,:,3), k, l, st%w1(:,:,:,2), transpose=.true.)
       do m = 1, 3
          source = source + 4._dp*st%cflat(ipack(m,m),ipack(k,l))*st%w1(:,:,:,2)
       enddo
    enddo
 enddo
 energy = -sum(source*st%psi)*st%mesh%dx**3

end subroutine isolated_energy

!-----------------------------------------------------------------------
!+
!  Width of body a as a Gaussian on a mesh of nested patches
!+
!-----------------------------------------------------------------------
pure real(dp) function body_width(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 body_width = st%width(a)
 if (body_width > 0._dp) return
 if (st%hole(a)) then
    body_width = st%mesh%sigma*mesh_finest(st%mesh)
 else
    body_width = st%mesh%sigma*st%mesh%dx
 endif

end function body_width

!-----------------------------------------------------------------------
!+
!  Set the components of f to zero at the nodes covered by a finer
!  patch, where no equation is imposed and no unknown lives
!+
!-----------------------------------------------------------------------
subroutine mask_covered(mesh, f)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(inout) :: f(:,:,:,:)
 integer :: ic

 if (.not.allocated(mesh%vol)) return
 do ic = 1, size(f, 4)
    where (mesh%vol == 0._dp) f(:,:,:,ic) = 0._dp
 enddo

end subroutine mask_covered

!-----------------------------------------------------------------------
!+
!  Turn the derivative of a sum over nested patches with respect to
!  the node values of a field into the derivative per unit volume: what
!  belongs to a covered node is given to the node that covers it, and
!  each node is divided by the volume of its cell
!+
!-----------------------------------------------------------------------
subroutine per_volume(mesh, f)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(inout) :: f(:,:,:,:)
 integer :: ic

 if (.not.allocated(mesh%vol)) return
 do ic = 1, size(f, 4)
    call mesh_restrict_transpose(mesh, f(:,:,:,ic))
    where (mesh%vol > 0._dp) f(:,:,:,ic) = f(:,:,:,ic)/mesh%vol
 enddo

end subroutine per_volume

!-----------------------------------------------------------------------
!+
!  Give f the values of u at the covered nodes: there the operators of
!  the linear solvers are the identity
!+
!-----------------------------------------------------------------------
subroutine covered_identity(mesh, n, nk, u, f)
 type(mesh_t), intent(in)    :: mesh
 integer,      intent(in)    :: n, nk
 real(dp),     intent(in)    :: u(n,n,nk,4)
 real(dp),     intent(inout) :: f(n,n,nk,4)
 integer :: ic

 if (.not.allocated(mesh%vol)) return
 do ic = 1, 4
    where (mesh%vol == 0._dp) f(:,:,:,ic) = u(:,:,:,ic)
 enddo

end subroutine covered_identity

!-----------------------------------------------------------------------
!+
!  Transverse-traceless projection of the packed tensor f, taken to
!  fall off as r^-power beyond an isolated mesh (1 by default). On an
!  isolated mesh the projection is not symmetric, and it can be
!  applied transposed. There one application leaves a divergence of
!  the order of the error of the stencils, and it is applied
!  st%tt_passes times, each application reducing what the last left.
!+
!-----------------------------------------------------------------------
subroutine project(st, f, power, transposed)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(inout) :: f(:,:,:,:)
 real(dp),      intent(in), optional :: power
 logical,       intent(in), optional :: transposed
 integer :: ipass, niter

 if (st%mesh%periodic) then
    call tt_project(st%mesh, f)
    return
 endif
 st%tt_power = 1._dp
 if (present(power)) st%tt_power = power
 st%tt_transposed = .false.
 if (present(transposed)) st%tt_transposed = transposed
 niter = 0
 do ipass = 1, st%tt_passes
    call project_isolated(st, f)
    niter = niter + st%tt_iterations
 enddo
 st%tt_iterations = niter

end subroutine project

!-----------------------------------------------------------------------
!+
!  Transverse-traceless projection on an isolated mesh or on nested
!  patches (tt_projection): the trace is removed, and then the
!  symmetric trace-free gradient G v of the vector that has the same
!  divergence,  K v = D.(T f), K being half the Laplacian plus a sixth
!  of the gradient of the divergence. The vector is found by GMRES
!  preconditioned with the multigrid Poisson solver. Transposed, the
!  result is T f - T D.^T y with K^T y = G^T T f.
!+
!-----------------------------------------------------------------------
subroutine project_isolated(st, f)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(inout) :: f(:,:,:,:)
 integer, parameter :: mrestart = 30
 real(dp), allocatable :: b(:), x(:)
 integer :: n, nk, nv, ierr, ic

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 nv = 3*n*n*nk
 if (.not.allocated(st%tv)) allocate(st%tv(n,n,nk,3,3), st%tw(n,n,nk,6))
 allocate(b(nv), x(nv))
 associate(v => st%tv(:,:,:,:,1), r => st%tv(:,:,:,:,2), t => st%tw, p => st%tt_power)
    if (st%tt_transposed) then
       do ic = 1, 6
          call mesh_restrict_transpose(st%mesh, f(:,:,:,ic))
       enddo
       call remove_trace(f)
       call tensor_divergence(st%mesh, f, p - 1._dp, .true., .true., r)
    else
       call remove_trace(f)
       call tensor_divergence(st%mesh, f, p, .false., .false., r)
    endif
    call longitudinal_precondition(st, r, v)
    b = reshape(v, (/nv/))
    x = 0._dp
    call gmres(nv, longitudinal_func, st, b, x, st%tt_tol, st%maxit, mrestart, st%tt_iterations, ierr)
    if (ierr /= 0) write(*,'(a,i5,a)') ' WARNING: transverse-traceless projection not converged after ', &
                                       st%tt_iterations, ' iterations'
    if (st%verbose) write(*,'(a,i4)') '   projection: iterations ', st%tt_iterations
    v = reshape(x, (/n, n, nk, 3/))
    if (st%tt_transposed) then
       call symmetric_gradient(st%mesh, v, p, .true., .false., t)
       call remove_trace(t)
       f = f - t
       call mask_covered(st%mesh, f)
    else
       call symmetric_gradient(st%mesh, v, p - 1._dp, .false., .true., t)
       f = f - t
       do ic = 1, 6
          call mesh_restrict(st%mesh, f(:,:,:,ic))
       enddo
    endif
 end associate
 deallocate(b, x)

end subroutine project_isolated

!-----------------------------------------------------------------------
!+
!  Approximate inverse u of the operator of the longitudinal part
!  applied to the vector r, which is changed: twice the inverse of the
!  Laplacian of each component, at the nodes that carry unknowns
!+
!-----------------------------------------------------------------------
subroutine longitudinal_precondition(st, r, u)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(inout) :: r(:,:,:,:)
 real(dp),      intent(out)   :: u(:,:,:,:)
 integer :: ic

 call mask_covered(st%mesh, r)
 do ic = 1, 3
    if (.not.allocated(st%mesh%lo)) then
       call poisson_isolated(st, r(:,:,:,ic), u(:,:,:,ic))
    elseif (st%tt_transposed) then
       call poisson_patches_transposed(st, r(:,:,:,ic), u(:,:,:,ic))
    else
       call poisson_patches(st, r(:,:,:,ic), u(:,:,:,ic))
    endif
 enddo
 call mask_covered(st%mesh, u)
 u = 2._dp*u

end subroutine longitudinal_precondition

!-----------------------------------------------------------------------
!+
!  Preconditioned operator of the longitudinal part acting on the
!  vector u, for the linear solver; the identity at covered nodes
!+
!-----------------------------------------------------------------------
subroutine longitudinal_func(nv, ctx, u, f)
 integer,  intent(in)    :: nv
 class(*), intent(inout) :: ctx
 real(dp), intent(in)    :: u(nv)
 real(dp), intent(out)   :: f(nv)
 integer :: n, nk, ic

 select type(ctx)
 type is (admtt_t)
    n  = ctx%mesh%n
    nk = mesh_nk(ctx%mesh)
    associate(v => ctx%tv(:,:,:,:,1), r => ctx%tv(:,:,:,:,2), w => ctx%tv(:,:,:,:,3))
       v = reshape(u, (/n, n, nk, 3/))
       call mask_covered(ctx%mesh, v)
       call longitudinal_operator(ctx%mesh, ctx%tt_power, ctx%tt_transposed, v, r)
       call longitudinal_precondition(ctx, r, w)
       if (allocated(ctx%mesh%vol)) then
          v = reshape(u, (/n, n, nk, 3/))
          do ic = 1, 3
             where (ctx%mesh%vol == 0._dp) w(:,:,:,ic) = v(:,:,:,ic)
          enddo
       endif
       f = reshape(w, (/nv/))
    end associate
 end select

end subroutine longitudinal_func

!-----------------------------------------------------------------------
!+
!  Remove the mean of each component of a field
!+
!-----------------------------------------------------------------------
pure subroutine remove_mean(f)
 real(dp), intent(inout) :: f(:,:,:,:)
 integer :: ic

 do ic = 1, size(f, 4)
    f(:,:,:,ic) = f(:,:,:,ic) - sum(f(:,:,:,ic))/size(f(:,:,:,ic))
 enddo

end subroutine remove_mean

!-----------------------------------------------------------------------
!+
!  Approximate inverse of the elliptic operators on fields of zero
!  mean: to leading order the scalar equation is (Psi/2 pi) Laplacian
!  and the vector equation is -2 Psi^4 Laplacian, and their transposes
!  have the factors of Psi on the other side
!+
!-----------------------------------------------------------------------
subroutine precondition(st, transposed, r, u)
 type(admtt_t), intent(inout) :: st
 logical,       intent(in)    :: transposed
 real(dp),      intent(inout) :: r(:,:,:,:)
 real(dp),      intent(out)   :: u(:,:,:,:)
 integer :: ic

 ! the mean of each constraint is not imposed: it must be removed before
 ! the scaling, or the scaled equations would leave a different mode free
 call mask_covered(st%mesh, r)
 if (.not.transposed) then
    if (st%mesh%periodic) call remove_mean(r)
    call scale_by_psi(st%pf, r)
 endif
 if (st%mesh%periodic) then
    do ic = 1, 3, 2
       call poisson_periodic_pair(st%mesh, r(:,:,:,ic), r(:,:,:,ic+1), u(:,:,:,ic), u(:,:,:,ic+1))
    enddo
 elseif (allocated(st%mesh%lo)) then
    do ic = 1, 4
       if (transposed) then
          call poisson_patches_transposed(st, r(:,:,:,ic), u(:,:,:,ic))
       else
          call poisson_patches(st, r(:,:,:,ic), u(:,:,:,ic))
       endif
    enddo
    call mask_covered(st%mesh, u)
 else
    do ic = 1, 4
       call poisson_isolated(st, r(:,:,:,ic), u(:,:,:,ic))
    enddo
 endif
 if (transposed) call scale_by_psi(st%pf, u)
 u(:,:,:,1)   = 2._dp*pi*u(:,:,:,1)
 u(:,:,:,2:4) = -0.5_dp*u(:,:,:,2:4)

end subroutine precondition

!-----------------------------------------------------------------------
!+
!  Approximate solution u of Laplacian(u) = f on an isolated mesh, with
!  u falling off as 1/r: a fixed number of multigrid cycles from zero,
!  which is a linear operation on f
!+
!-----------------------------------------------------------------------
subroutine poisson_isolated(st, f, u)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: f(:,:,:)
 real(dp),      intent(out)   :: u(:,:,:)
 integer  :: n, ncycle, ierr, nk
 real(dp) :: res

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 if (.not.allocated(st%mg%blk)) then
    call amr_init(st%mg, (/n, n, n/), (/st%mesh%dx, st%mesh%dx, st%mesh%dx/), st%mesh%xmin, &
                  (/bc_outgoing, bc_outgoing, bc_outgoing/), ell_nvar, 8, 0, 1, ierr)
    st%ell%order = 2
    st%ell%bc = ell_falloff
 endif
 st%ell%centre = st%mesh%centre
 st%mg%origin = st%mesh%xmin
 associate(a => st%mg%blk(0)%u)
    a = 0._dp
    a(1:n,1:n,1:n,ell_rhs) = f
    call elliptic_solve(st%ell, st%mg, 0._dp, st%precond_cycles, ncycle, res, ierr)
    u = a(1:n,1:n,1:n,ell_u)
 end associate

end subroutine poisson_isolated

!-----------------------------------------------------------------------
!+
!  As poisson_isolated on nested patches: the patches are copied to
!  the blocks of a hierarchy with the same nodes, on which the
!  multigrid cycles run. The patches must be made of whole blocks
!  (see patch_hierarchy).
!+
!-----------------------------------------------------------------------
subroutine poisson_patches(st, f, u)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(inout) :: f(:,:,:)
 real(dp),      intent(out)   :: u(:,:,:)
 integer  :: ncycle, ierr
 real(dp) :: res

 if (.not.allocated(st%mg%blk)) call patch_hierarchy(st%mesh, st%mg, st%ell)
 st%ell%centre = st%mesh%centre
 st%mg%origin = st%mesh%xmin
 ! covered nodes hold the source of the nodes that cover them
 call mesh_restrict(st%mesh, f)
 call copy_patches(st%mesh, st%mg, .true., ell_rhs, f)
 call elliptic_solve(st%ell, st%mg, 0._dp, st%precond_cycles, ncycle, res, ierr)
 call copy_patches(st%mesh, st%mg, .false., ell_u, u)

end subroutine poisson_patches

!-----------------------------------------------------------------------
!+
!  Approximate solution u of the transposed Laplacian on nested
!  patches, L^T u = f. The inverse of the Laplacian is a Green's
!  function times the volume of the cell of the source, so its
!  transpose is the multigrid solve between the inverse of the cell
!  volumes and the volumes. That is accurate for smooth fields only:
!  where patches meet, the transposed stencils are not a consistent
!  Laplacian, and the solution has a part at the scale of the mesh
!  there. Each multigrid solve is therefore followed by damped Jacobi
!  sweeps on the transposed stencils themselves, and the whole is
!  repeated on the residual. A fixed linear operation on f.
!+
!-----------------------------------------------------------------------
subroutine poisson_patches_transposed(st, f, u)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: f(:,:,:)
 real(dp),      intent(out)   :: u(:,:,:)
 real(dp), parameter :: damping = 0.7_dp
 ! central weight of the second-derivative stencil of order 2, 4, 6
 real(dp), parameter :: centre(3) = (/-2._dp, -2.5_dp, -49._dp/18._dp/)
 real(dp), allocatable :: res(:,:,:), du(:,:,:), diag(:,:,:)
 integer :: n, nk, k, it, is

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 allocate(res(n,n,nk), du(n,n,nk), diag(n,n,nk))
 ! diagonal of the Laplacian of the order in use
 do k = 1, nk
    diag(:,:,k) = 3._dp*centre(st%mesh%order/2)/(st%mesh%dx/2**st%mesh%level((k - 1)/n + 1))**2
 enddo
 u   = 0._dp
 res = f
 do it = 1, st%precond_passes
    where (st%mesh%vol > 0._dp)
       res = res/st%mesh%vol
    elsewhere
       res = 0._dp
    end where
    call poisson_patches(st, res, du)
    u = u + du*st%mesh%vol
    do is = 1, st%precond_sweeps
       call mesh_laplacian(st%mesh, u, res, transpose=.true.)
       where (st%mesh%vol > 0._dp) u = u + damping*(f - res)/diag
    enddo
    call mesh_laplacian(st%mesh, u, res, transpose=.true.)
    res = f - res
 enddo
 deallocate(res, du, diag)

end subroutine poisson_patches_transposed

!-----------------------------------------------------------------------
!+
!  Hierarchy of blocks g with the nodes of the nested patches of mesh,
!  and the settings ell of the multigrid solver on it
!+
!-----------------------------------------------------------------------
subroutine patch_hierarchy(mesh, g, ell)
 type(mesh_t),     intent(in)    :: mesh
 type(amr_grid),   intent(inout) :: g
 type(elliptic_t), intent(inout) :: ell
 integer, allocatable :: lev(:), c(:,:)
 integer :: n, nb, p, i, j, k, m, nblk, ierr

 n  = mesh%n
 nb = 8
 ! blocks are refined eight at a time, so a patch is made of pairs of them
 if (any(modulo(mesh%lo, 2*nb) /= 0) .or. modulo(n, 2*nb) /= 0) &
    error stop 'admtt: nested patches must start and end at multiples of 16 nodes'
 call amr_init(g, (/n, n, n/), (/mesh%dx, mesh%dx, mesh%dx/), mesh%xmin, &
               (/bc_outgoing, bc_outgoing, bc_outgoing/), ell_nvar, nb, maxval(mesh%level), 1, ierr)
 if (ierr /= 0) error stop 'admtt: could not set up the hierarchy of the preconditioner'
 m    = n/nb
 nblk = (mesh%npatch - 1)*m**3
 allocate(lev(nblk), c(3,nblk))
 nblk = 0
 do p = 2, mesh%npatch
    do k = 0, m - 1
       do j = 0, m - 1
          do i = 0, m - 1
             nblk = nblk + 1
             lev(nblk) = mesh%level(p)
             c(:,nblk) = mesh%lo(:,p)/nb + (/i, j, k/)
          enddo
       enddo
    enddo
 enddo
 if (nblk > 0) then
    call amr_build_from_blocks(g, lev, c, ierr)
    if (ierr /= 0) error stop 'admtt: the nested patches are not a valid hierarchy of blocks'
 endif
 ell%order = 2
 ell%bc = ell_falloff
 deallocate(lev, c)

end subroutine patch_hierarchy

!-----------------------------------------------------------------------
!+
!  Copy the stacked field f to variable ivar of the blocks of g
!  (toblocks), or that variable to f
!+
!-----------------------------------------------------------------------
subroutine copy_patches(mesh, g, toblocks, ivar, f)
 type(mesh_t),   intent(in)    :: mesh
 type(amr_grid), intent(inout) :: g
 logical,        intent(in)    :: toblocks
 integer,        intent(in)    :: ivar
 real(dp),       intent(inout) :: f(:,:,:)
 integer :: id, p, n, nb, o(3), k0

 n = mesh%n
 do id = 0, g%nblk
    if (id == 0) then
       p  = 1
       nb = n
       o  = 0
    else
       nb = g%nb
       do p = 2, mesh%npatch
          o = g%blk(id)%c*nb - mesh%lo(:,p)
          if (mesh%level(p) == g%blk(id)%level .and. all(o >= 0 .and. o < n)) exit
       enddo
       if (p > mesh%npatch) error stop 'admtt: a block of the preconditioner is in no patch'
    endif
    k0 = (p - 1)*n + o(3)
    if (toblocks) then
       g%blk(id)%u(:,:,:,:) = 0._dp
       g%blk(id)%u(1:nb,1:nb,1:nb,ivar) = f(o(1)+1:o(1)+nb,o(2)+1:o(2)+nb,k0+1:k0+nb)
    else
       f(o(1)+1:o(1)+nb,o(2)+1:o(2)+nb,k0+1:k0+nb) = g%blk(id)%u(1:nb,1:nb,1:nb,ivar)
    endif
 enddo

end subroutine copy_patches

!-----------------------------------------------------------------------
!+
!  Divide the scalar component of f by Psi and the vector components
!  by Psi^4
!+
!-----------------------------------------------------------------------
pure subroutine scale_by_psi(pf, f)
 real(dp), intent(in)    :: pf(:,:,:)
 real(dp), intent(inout) :: f(:,:,:,:)
 integer :: ic

 f(:,:,:,1) = f(:,:,:,1)/pf
 do ic = 2, 4
    f(:,:,:,ic) = f(:,:,:,ic)/pf**4
 enddo

end subroutine scale_by_psi

!-----------------------------------------------------------------------
!+
!  Separation of mesh node (i,j,k) from position x, to the nearest
!  periodic image
!+
!-----------------------------------------------------------------------
pure function separation(mesh, i, j, k, x) result(d)
 type(mesh_t), intent(in) :: mesh
 integer,      intent(in) :: i, j, k
 real(dp),     intent(in) :: x(3)
 real(dp) :: d(3), box

 box = mesh%n*mesh%dx
 d   = mesh_node(mesh, i, j, k) - x
 if (mesh%periodic) d = d - box*nint(d/box)

end function separation

!-----------------------------------------------------------------------
!+
!  Width of the short-range part of the field of a hole: cells times
!  the finest mesh spacing for trumpets; otherwise that of the Gaussian particles, or two
!  mesh spacings if those are not in use
!+
!-----------------------------------------------------------------------
pure real(dp) function split_width(mesh, trumpet, cells)
 type(mesh_t), intent(in) :: mesh
 logical,      intent(in) :: trumpet
 real(dp),     intent(in) :: cells

 if (trumpet) then
    split_width = cells*mesh_finest(mesh)
 elseif (mesh%sigma > 0._dp) then
    split_width = mesh%sigma*mesh%dx
 else
    split_width = 2._dp*mesh%dx
 endif

end function split_width

!-----------------------------------------------------------------------
!+
!  Set the width of the short-range fields of the holes (held in the
!  tables of their momentum fields) from the kind of hole present
!+
!-----------------------------------------------------------------------
subroutine set_split(st)
 type(admtt_t), intent(inout) :: st
 real(dp) :: s
 logical  :: anytrumpet

 anytrumpet = any(st%hole .and. st%trumpet)
 s = split_width(st%mesh, anytrumpet, st%trumpet_cells)
 if (anytrumpet .and. singular_range(.true., s) > 0.5_dp*st%mesh%n*mesh_finest(st%mesh)) &
    error stop 'admtt: the short-range fields of a trumpet are wider than half the box'
 if (s /= st%tab%s) call hole_tables(s, st%tab)

end subroutine set_split

!-----------------------------------------------------------------------
!+
!  Separation of position xa from xb, to the nearest periodic image
!+
!-----------------------------------------------------------------------
pure function pair_separation(mesh, xa, xb) result(d)
 type(mesh_t), intent(in) :: mesh
 real(dp),     intent(in) :: xa(3), xb(3)
 real(dp) :: d(3), box

 box = mesh%n*mesh%dx
 d   = xa - xb
 if (mesh%periodic) d = d - box*nint(d/box)

end function pair_separation

!-----------------------------------------------------------------------
!+
!  True if body a is a wormhole puncture, whose charge is an unknown
!+
!-----------------------------------------------------------------------
pure logical function wormhole(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 wormhole = st%hole(a) .and. .not.st%trumpet(a)

end function wormhole

!-----------------------------------------------------------------------
!+
!  True if body a is a trumpet whose scale is an unknown
!+
!-----------------------------------------------------------------------
pure logical function scaled(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 scaled = st%hole(a) .and. st%trumpet(a) .and. st%trumpet_scale

end function scaled

!-----------------------------------------------------------------------
!+
!  True if the singular part of body a carries an unknown: the charge
!  of a wormhole or the scale of a trumpet
!+
!-----------------------------------------------------------------------
pure logical function has_unknown(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 has_unknown = wormhole(st, a) .or. scaled(st, a)

end function has_unknown

!-----------------------------------------------------------------------
!+
!  Scale of the singular conformal factor of hole a: its unknown for a
!  trumpet with a scale, otherwise one
!+
!-----------------------------------------------------------------------
pure real(dp) function hole_scale(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 hole_scale = 1._dp
 if (scaled(st, a)) hole_scale = st%alpha(a)

end function hole_scale

!-----------------------------------------------------------------------
!+
!  Coefficient of the singular conformal factor of hole a: the charge
!  of a wormhole, one for a trumpet
!+
!-----------------------------------------------------------------------
pure real(dp) function hole_coef(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 hole_coef = 1._dp
 if (wormhole(st, a)) hole_coef = st%alpha(a)

end function hole_coef

!-----------------------------------------------------------------------
!+
!  Radial derivatives f(0:3) of the short-range singular conformal
!  factor of a hole of mass m at radius r: that of unit charge for a
!  wormhole, the cut-off profile of a trumpet of scale q for a trumpet.
!  With dq = .true. the derivative of that with respect to the unknown
!  of the hole instead (for a trumpet, to second order only).
!+
!-----------------------------------------------------------------------
pure subroutine singular_profile(trumpet, m, s, q, dq, r, f)
 logical,  intent(in)  :: trumpet, dq
 real(dp), intent(in)  :: m, s, q, r
 real(dp), intent(out) :: f(0:3)
 real(dp) :: f0(0:3), f1(0:3)

 if (trumpet) then
    call trumpet_scaled(m, s, r, q, f0, f1)
    f = merge(f1, f0, dq)
 else
    call short_range(1._dp, s, r, f)
 endif

end subroutine singular_profile

!-----------------------------------------------------------------------
!+
!  Range of the short-range singular conformal factor of a hole
!+
!-----------------------------------------------------------------------
pure real(dp) function singular_range(trumpet, s)
 logical,  intent(in) :: trumpet
 real(dp), intent(in) :: s

 singular_range = cutoff*s
 if (trumpet) singular_range = trumpet_range(s)

end function singular_range

!-----------------------------------------------------------------------
!+
!  Add coef times the short-range singular conformal factor of a hole of
!  mass m, scale q and short-range width s at x, or with dq its
!  derivative with respect to the unknown of the hole (see
!  singular_profile), and its first and second derivatives, to ps, dps,
!  d2ps
!+
!-----------------------------------------------------------------------
subroutine add_singular(mesh, s, x, trumpet, m, q, dq, coef, ps, dps, d2ps)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: s, x(3), m, q, coef
 logical,      intent(in)    :: trumpet, dq
 real(dp),     intent(inout) :: ps(:,:,:), dps(:,:,:,:), d2ps(:,:,:,:)
 real(dp) :: f(0:3), d(3), df(3), d2f(6), d3f(3,6)
 integer  :: i, j, k, n, nk

 n = mesh%n
 nk = mesh_nk(mesh)
 !$omp parallel do default(shared) private(i,j,k,d,f,df,d2f,d3f)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          d = separation(mesh, i, j, k, x)
          if (norm2(d) > singular_range(trumpet, s)) cycle
          call singular_profile(trumpet, m, s, q, dq, norm2(d), f)
          call radial_derivs(coef*f, d, df, d2f, d3f)
          ps(i,j,k)     = ps(i,j,k) + coef*f(0)
          dps(i,j,k,:)  = dps(i,j,k,:) + df
          d2ps(i,j,k,:) = d2ps(i,j,k,:) + d2f
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine add_singular

!-----------------------------------------------------------------------
!+
!  Sums over the mesh of the derivatives of W with respect to Psi and
!  its derivatives (left in st by admtt_transpose) against the
!  short-range singular conformal factor of hole a without its
!  coefficient (m0) and against the gradient of that field (mg); with
!  dq, m0 is against the derivative of the field with respect to the
!  unknown of the hole, and mg is not meaningful
!+
!-----------------------------------------------------------------------
subroutine singular_moments(st, a, dq, m0, mg)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: a
 logical,       intent(in)  :: dq
 real(dp),      intent(out) :: m0, mg(3)
 real(dp) :: f(0:3), d(3), df(3), d2f(6), d3f(3,6), s, g1, g2, g3
 integer  :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 s = st%tab%s
 m0 = 0._dp; g1 = 0._dp; g2 = 0._dp; g3 = 0._dp
 !$omp parallel do default(shared) private(i,j,k,d,f,df,d2f,d3f) reduction(+:m0,g1,g2,g3)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          d = separation(st%mesh, i, j, k, st%x(:,a))
          if (norm2(d) > singular_range(st%trumpet(a), s)) cycle
          call singular_profile(st%trumpet(a), st%m(a), s, hole_scale(st, a), dq, norm2(d), f)
          call radial_derivs(f, d, df, d2f, d3f)
          m0 = m0 + st%a0(i,j,k)*f(0) + dot_product(st%a1(i,j,k,:), df) + dot_product(st%a2(i,j,k,:), d2f)
          g1 = g1 + st%a0(i,j,k)*df(1) + dot_product(st%a1(i,j,k,:), d2f(ipack(:,1))) &
                  + dot_product(st%a2(i,j,k,:), d3f(1,:))
          g2 = g2 + st%a0(i,j,k)*df(2) + dot_product(st%a1(i,j,k,:), d2f(ipack(:,2))) &
                  + dot_product(st%a2(i,j,k,:), d3f(2,:))
          g3 = g3 + st%a0(i,j,k)*df(3) + dot_product(st%a1(i,j,k,:), d2f(ipack(:,3))) &
                  + dot_product(st%a2(i,j,k,:), d3f(3,:))
       enddo
    enddo
 enddo
 !$omp end parallel do
 mg = (/g1, g2, g3/)

end subroutine singular_moments

!-----------------------------------------------------------------------
!+
!  Conformal factor at a hole of unit charge due to the long-range
!  part of its own singular field, as seen through the Gaussian
!  interpolation of width s: the central potential of a Gaussian cloud
!  of width sqrt(2) s
!+
!-----------------------------------------------------------------------
pure real(dp) function own_potential(s)
 real(dp), intent(in) :: s

 own_potential = 1._dp/(2._dp*sqrt(pi)*s)

end function own_potential

!-----------------------------------------------------------------------
!+
!  Short-range singular conformal factor of hole b at the position xa,
!  and its gradient there; with dq, its derivative with respect to the
!  unknown of hole b instead
!+
!-----------------------------------------------------------------------
pure subroutine pair_field(st, b, xa, dq, pot, grad)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: b
 real(dp),      intent(in)  :: xa(3)
 logical,       intent(in)  :: dq
 real(dp),      intent(out) :: pot, grad(3)
 real(dp) :: f(0:3), d(3), d2f(6), d3f(3,6)

 d = pair_separation(st%mesh, xa, st%x(:,b))
 pot  = 0._dp
 grad = 0._dp
 if (norm2(d) > singular_range(st%trumpet(b), st%tab%s)) return
 call singular_profile(st%trumpet(b), st%m(b), st%tab%s, hole_scale(st, b), dq, norm2(d), f)
 if (.not.dq) f = hole_coef(st, b)*f
 call radial_derivs(f, d, grad, d2f, d3f)
 pot = f(0)

end subroutine pair_field

!-----------------------------------------------------------------------
!+
!  Contribution of the long-range field of hole a, per unit of its
!  unknown, to its own regular conformal factor
!+
!-----------------------------------------------------------------------
pure real(dp) function own_response(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a

 own_response = 0._dp
 if (wormhole(st, a)) own_response = -own_potential(st%tab%s)

end function own_response

!-----------------------------------------------------------------------
!+
!  Fraction chi of the analytic momentum left out of the
!  transverse-traceless projection: one near each trumpet, zero elsewhere
!+
!-----------------------------------------------------------------------
subroutine set_exclusion(st)
 type(admtt_t), intent(inout) :: st
 real(dp) :: d(3), f(0:1), s
 integer  :: a, i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 s = st%tab%s
 st%chi = 0._dp
 do a = 1, st%nb
    if (.not.st%trumpet(a)) cycle
    !$omp parallel do default(shared) private(i,j,k,d,f)
    do k = 1, nk
       do j = 1, n
          do i = 1, n
             d = separation(st%mesh, i, j, k, st%x(:,a))
             if (norm2(d) >= exclusion_range(s)) cycle
             call exclusion_profile(s, norm2(d), f)
             st%chi(i,j,k) = st%chi(i,j,k) + f(0)
          enddo
       enddo
    enddo
    !$omp end parallel do
 enddo

end subroutine set_exclusion

!-----------------------------------------------------------------------
!+
!  Mask of the transverse-traceless field: the product over the trumpets
!  of one less the horizon mask of each
!+
!-----------------------------------------------------------------------
subroutine set_mask(st)
 type(admtt_t), intent(inout) :: st
 integer :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 st%mask = 1._dp
 if (.not.any(st%trumpet)) return
 !$omp parallel do default(shared) private(i,j,k)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          st%mask(i,j,k) = mask_others(st, 0, i, j, k)
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine set_mask

!-----------------------------------------------------------------------
!+
!  Product over the trumpets other than a of one less their horizon
!  masks at node (i,j,k)
!+
!-----------------------------------------------------------------------
pure real(dp) function mask_others(st, a, i, j, k)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a, i, j, k
 real(dp) :: d(3), f(0:1)
 integer  :: b

 mask_others = 1._dp
 do b = 1, st%nb
    if (b == a .or. .not.st%trumpet(b)) cycle
    d = separation(st%mesh, i, j, k, st%x(:,b))
    if (norm2(d) >= horizon_mask_range(st%m(b))) cycle
    call horizon_mask(st%m(b), norm2(d), f)
    mask_others = mask_others*(1._dp - f(0))
 enddo

end function mask_others

!-----------------------------------------------------------------------
!+
!  Force on trumpet a from the motion of its mask, for derivatives gh
!  and gpi of W with respect to the masked field M h and M pim
!+
!-----------------------------------------------------------------------
function mask_force(st, a, gh, gpi) result(force)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a
 real(dp),      intent(in) :: gh(:,:,:,:), gpi(:,:,:,:)
 real(dp) :: force(3), d(3), f(0:1), r
 integer  :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 force = 0._dp
 !$omp parallel do default(shared) private(i,j,k,d,f,r) reduction(+:force)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          d = separation(st%mesh, i, j, k, st%x(:,a))
          r = norm2(d)
          if (r >= horizon_mask_range(st%m(a))) cycle
          call horizon_mask(st%m(a), r, f)
          if (f(1) == 0._dp) cycle
          ! moving the hole by dx changes M at the node by mask_others f' d.dx/r
          force = force - mask_others(st, a, i, j, k)*f(1)*d/r &
                * sum(gh(i,j,k,:)*st%h(i,j,k,:) + gpi(i,j,k,:)*st%pim(i,j,k,:))
       enddo
    enddo
 enddo
 !$omp end parallel do
 force = force*st%mesh%dx**3

end function mask_force

!-----------------------------------------------------------------------
!+
!  Coefficient c of the confining energy at node (i,j,k), kappa times the
!  sum over the trumpets of their horizon masks over their masses, or (with
!  a > 0) the derivative dc of that of trumpet a with respect to its
!  position
!+
!-----------------------------------------------------------------------
pure subroutine confine_coef(st, a, i, j, k, c, dc)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: a, i, j, k
 real(dp),      intent(out) :: c, dc(3)
 real(dp) :: d(3), f(0:1)
 integer  :: b

 c  = 0._dp
 dc = 0._dp
 do b = 1, st%nb
    if (.not.st%trumpet(b) .or. (a > 0 .and. b /= a)) cycle
    d = separation(st%mesh, i, j, k, st%x(:,b))
    if (norm2(d) >= horizon_mask_range(st%m(b))) cycle
    call horizon_mask(st%m(b), norm2(d), f)
    c = c + confine_freq*f(0)/st%m(b)
    if (a > 0 .and. f(1) /= 0._dp) dc = -confine_freq*f(1)*d/(norm2(d)*st%m(b))
 enddo

end subroutine confine_coef

!-----------------------------------------------------------------------
!+
!  Field energy density e = [16 pi pim.pim + h.h/(16 pi)]/2 at a node
!+
!-----------------------------------------------------------------------
pure real(dp) function field_density(st, i, j, k)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: i, j, k

 field_density = 0.5_dp*sum(wpack*(fourpi4*st%pim(i,j,k,:)**2 + st%h(i,j,k,:)**2/fourpi4))

end function field_density

!-----------------------------------------------------------------------
!+
!  Confining energy H_c of the field inside the trumpets, and its
!  derivative with respect to the position of trumpet a if a > 0
!+
!-----------------------------------------------------------------------
subroutine confine_energy(st, a, ec, dec)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: a
 real(dp),      intent(out) :: ec, dec(3)
 real(dp) :: c, dc(3), e
 integer  :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 ec  = 0._dp
 dec = 0._dp
 if (.not.any(st%trumpet)) return
 !$omp parallel do default(shared) private(i,j,k,c,dc,e) reduction(+:ec,dec)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          call confine_coef(st, a, i, j, k, c, dc)
          if (c == 0._dp .and. all(dc == 0._dp)) cycle
          e   = field_density(st, i, j, k)
          ec  = ec + c*e*mesh_weight(st%mesh, i, j, k)
          dec = dec + dc*e*mesh_weight(st%mesh, i, j, k)
       enddo
    enddo
 enddo
 !$omp end parallel do
 ec  = ec*st%mesh%dx**3
 dec = dec*st%mesh%dx**3

end subroutine confine_energy

!-----------------------------------------------------------------------
!+
!  Add the rates of the field from the confining energy, dh/dt =
!  16 pi c pim and dpim/dt = -c h/(16 pi), before their projection
!+
!-----------------------------------------------------------------------
subroutine add_confine_rates(st, dhdt, dpimdt)
 type(admtt_t), intent(in)    :: st
 real(dp),      intent(inout) :: dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: c, dc(3)
 integer  :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 if (.not.any(st%trumpet)) return
 !$omp parallel do default(shared) private(i,j,k,c,dc)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          call confine_coef(st, 0, i, j, k, c, dc)
          if (c == 0._dp) cycle
          dhdt(i,j,k,:)   = dhdt(i,j,k,:) + fourpi4*c*st%pim(i,j,k,:)
          dpimdt(i,j,k,:) = dpimdt(i,j,k,:) - c*st%h(i,j,k,:)/fourpi4
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine add_confine_rates

!-----------------------------------------------------------------------
!+
!  Short-range momentum tensor and smooth source of the holes at the
!  mesh nodes: Bowen-York for a moving hole, and the trumpet momentum
!  for a trumpet
!+
!-----------------------------------------------------------------------
subroutine set_momentum_singular(st)
 type(admtt_t), intent(inout) :: st
 real(dp) :: d(3), xf(3,3), rho(3), dxf(3,3,3), drho(3,3), xt(3,3), rt(3)
 integer  :: a, i, j, k, l, m, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 st%anymom = .false.
 do a = 1, st%nb
    if (st%hole(a) .and. (st%trumpet(a) .or. any(st%p(:,a) /= 0._dp))) st%anymom = .true.
 enddo
 if (.not.st%anymom) return
 st%xs = 0._dp; st%rs = 0._dp
 call set_exclusion(st)
 do a = 1, st%nb
    if (.not.st%hole(a)) cycle
    if (.not.st%trumpet(a) .and. all(st%p(:,a) == 0._dp)) cycle
    !$omp parallel do default(shared) private(i,j,k,l,m,d,xf,rho,dxf,drho,xt,rt)
    do k = 1, nk
       do j = 1, n
          do i = 1, n
             d = separation(st%mesh, i, j, k, st%x(:,a))
             if (norm2(d) > cutoff*st%tab%s) cycle
             call hole_momentum_field(st%tab, d, st%p(:,a), .false., xf, rho, dxf, drho)
             if (st%trumpet(a)) then
                call trumpet_momentum_field(st%tab, d, trumpet_kappa(st%m(a)), .false., xt, rt, dxf, drho)
                xf  = xf + xt
                rho = rho + rt
             endif
             do m = 1, 3
                do l = 1, m
                   st%xs(i,j,k,ipack(l,m)) = st%xs(i,j,k,ipack(l,m)) + xf(l,m)
                enddo
             enddo
             st%rs(i,j,k,:) = st%rs(i,j,k,:) + rho
          enddo
       enddo
    enddo
    !$omp end parallel do
 enddo

end subroutine set_momentum_singular

!-----------------------------------------------------------------------
!+
!  Take out of the Hamiltonian constraint hc the product of the trumpet
!  momentum of each moving trumpet with its own Bowen-York momentum
!  (own_cross_term), and leave in st%dsq the derivative of what is
!  taken out, with its sign, with respect to the scale of each trumpet
!+
!-----------------------------------------------------------------------
subroutine remove_own_cross(st, hc)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(inout) :: hc(:,:,:)
 real(dp) :: d(3), c(3), dc(3,3), dcq(3)
 integer  :: a, i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 st%dsq = 0._dp
 if (.not.st%remove_own_cross) return
 do a = 1, st%nb
    if (.not.(st%hole(a) .and. st%trumpet(a)) .or. all(st%p(:,a) == 0._dp)) cycle
    !$omp parallel do default(shared) private(i,j,k,d,c,dc,dcq)
    do k = 1, nk
       do j = 1, n
          do i = 1, n
             d = separation(st%mesh, i, j, k, st%x(:,a))
             if (norm2(d) > cutoff*st%tab%s) cycle
             call own_cross_term(st%tab, d, st%m(a), hole_scale(st, a), .false., c, dc, dcq)
             hc(i,j,k) = hc(i,j,k) - dot_product(c, st%p(:,a))
             if (scaled(st, a)) st%dsq(i,j,k,a) = -dot_product(dcq, st%p(:,a))
          enddo
       enddo
    enddo
    !$omp end parallel do
 enddo

end subroutine remove_own_cross

!-----------------------------------------------------------------------
!+
!  Set the field momentum pim to the transverse-traceless part of the
!  short-range analytic momentum of the holes, Psi^-4 X, for the
!  conformal factor currently in st (excluding the part left out near a
!  trumpet): with it and h = 0 the momentum near a moving hole is the
!  Bowen-York one. The long-range tail of the trumpet momentum is not
!  included: on a periodic mesh it would be cut at the nearest image.
!  Call after admtt_solve, and solve again.
!+
!-----------------------------------------------------------------------
subroutine admtt_bowen_york(st)
 type(admtt_t), intent(inout) :: st
 integer :: ic

 call set_split(st)
 call set_momentum_singular(st)
 st%pim = 0._dp
 if (.not.st%anymom) return
 do ic = 1, 6
    st%pim(:,:,:,ic) = (1._dp - st%chi)*st%xs(:,:,:,ic)/st%pf**4
 enddo
 call project(st, st%pim, power_pim)

end subroutine admtt_bowen_york

!-----------------------------------------------------------------------
!+
!  Mass conditions of the holes,
!
!    c_a = alpha_a Psi_reg + q_a/(8 alpha_a Psi_reg) - m_a ,
!
!  where Psi_reg is the conformal factor at the hole without the
!  singular part of the hole itself and q = g_reg^ij p_i p_j with
!  g_reg = Psi_reg^4 delta + h there. The left side is the irreducible
!  mass of a Bowen-York hole to second order in its momentum. For a
!  trumpet with a scale q_a the condition is instead that the conformal
!  factor without its own singular part, as interpolated to the hole,
!  is one,
!
!    c_a = Psi_reg - 1 :
!
!  near the hole Psi is then q Psi_tr(q^2 r) plus a remainder with no
!  mean there, and the response of the hole to its surroundings is in
!  the analytic part instead of a cusp on the mesh. For a cloud or a
!  trumpet without a scale c_a = alpha_a, so that its unused unknown is
!  zero. Psi_reg, the
!  gradients of the mesh fields at the hole and the derivatives of the
!  condition are left in st.
!+
!-----------------------------------------------------------------------
subroutine admtt_hole_residual(st, c)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(out)   :: c(st%nb)
 real(dp) :: u(1), du(3,1), pot, grad(3), greg(6), q, al, pr
 integer  :: a, b, k

 st%w1(:,:,:,3) = st%psi
 do a = 1, st%nb
    c(a) = st%alpha(a)
    if (.not.has_unknown(st, a)) cycle
    call interpolate(st%mesh, st%x(:,a), 1, st%w1(:,:,:,3:3), u, du, body_width(st, a))
    st%preg(a)    = 1._dp + u(1) + st%alpha(a)*own_response(st, a)
    st%dureg(:,a) = du(:,1)
    do b = 1, st%nb
       if (b == a .or. .not.has_unknown(st, b)) cycle
       call pair_field(st, b, st%x(:,a), .false., pot, grad)
       st%preg(a) = st%preg(a) + pot
    enddo
    if (scaled(st, a)) then
       c(a) = st%preg(a) - 1._dp
       st%cpsi(a)  = 1._dp
       st%cq(a)    = 0._dp
       st%pup(:,a) = 0._dp
       st%dhreg(:,:,a) = 0._dp
       cycle
    endif
    call interpolate(st%mesh, st%x(:,a), 6, st%h, greg, st%dhreg(:,:,a), body_width(st, a))
    do k = 1, 3
       greg(ipack(k,k)) = greg(ipack(k,k)) + st%preg(a)**4
    enddo
    st%pup(:,a) = raise(greg, st%p(:,a))
    q  = dot_product(st%pup(:,a), st%p(:,a))
    al = st%alpha(a)
    pr = st%preg(a)
    c(a) = al*pr + q/(8._dp*al*pr) - st%m(a)
    ! q depends on Psi_reg through the inverse of the regular metric
    st%cq(a)   = 1._dp/(8._dp*al*pr)
    st%cpsi(a) = al - q/(8._dp*al*pr**2) - 4._dp*pr**3*dot_product(st%pup(:,a), st%pup(:,a))*st%cq(a)
 enddo

end subroutine admtt_hole_residual

!-----------------------------------------------------------------------
!+
!  Gradient a and second derivatives b (packed) of the scalar u: the
!  unmixed second derivatives use the compact stencil, which keeps the
!  elliptic operator for the conformal factor free of mesh-scale null
!  modes, and the mixed ones the gradient applied twice
!+
!-----------------------------------------------------------------------
subroutine scalar_derivs(mesh, u, a, b)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: u(:,:,:)
 real(dp),     intent(out) :: a(:,:,:,:), b(:,:,:,:)
 integer :: k, l

 do k = 1, 3
    call mesh_gradient(mesh, u, k, a(:,:,:,k))
    call mesh_second(mesh, u, k, k, b(:,:,:,ipack(k,k)))
 enddo
 do k = 1, 3
    do l = k + 1, 3
       call mesh_second(mesh, u, k, l, b(:,:,:,ipack(k,l)))
    enddo
 enddo

end subroutine scalar_derivs

!-----------------------------------------------------------------------
!+
!  Transpose of scalar_derivs: a0 - d_k a1_k + d_k d_l a2_kl on a
!  periodic mesh, with a2 packed; w is work space
!+
!-----------------------------------------------------------------------
subroutine scalar_derivs_transpose(mesh, a0, a1, a2, w, gu)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: a0(:,:,:), a1(:,:,:,:), a2(:,:,:,:)
 real(dp),     intent(out) :: w(:,:,:,:), gu(:,:,:)
 integer :: k, l

 gu = a0
 do k = 1, 3
    call mesh_gradient_adjoint(mesh, a1(:,:,:,k), k, w(:,:,:,2))
    gu = gu - w(:,:,:,2)
    do l = k, 3
       call mesh_second(mesh, a2(:,:,:,ipack(k,l)), k, l, w(:,:,:,2), transpose=.true.)
       gu = gu + w(:,:,:,2)
    enddo
 enddo

end subroutine scalar_derivs_transpose

!-----------------------------------------------------------------------
!+
!  First and second derivatives of the packed tensor h by the gradient
!  applied once and twice, for which the linear part of the curvature
!  of a transverse-traceless h vanishes identically and its energy is
!  positive
!+
!-----------------------------------------------------------------------
subroutine tensor_derivs(mesh, h, dg, d2g)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: h(:,:,:,:)
 real(dp),     intent(out) :: dg(:,:,:,:,:), d2g(:,:,:,:,:)
 integer :: ic, k, l

 do ic = 1, 6
    do k = 1, 3
       call mesh_gradient(mesh, h(:,:,:,ic), k, dg(:,:,:,ic,k))
    enddo
    do k = 1, 3
       do l = k, 3
          call mesh_gradient(mesh, dg(:,:,:,ic,k), l, d2g(:,:,:,ic,ipack(k,l)), fall_dh)
       enddo
    enddo
 enddo

end subroutine tensor_derivs

!-----------------------------------------------------------------------
!+
!  Add to the diagonal of the metric g and of its derivatives the
!  change of Psi^4 delta_ij for changes (dp, da, db) of Psi, its
!  gradient and its second derivatives about (p, a, b). With
!  full = .true. the conformal part Psi^4 delta_ij itself is added and
!  the changes are not used.
!+
!-----------------------------------------------------------------------
subroutine add_conformal(p, a, b, dp_, da, db, full, g, dg, d2g)
 real(dp), intent(in)    :: p(:,:,:), a(:,:,:,:), b(:,:,:,:), dp_(:,:,:), da(:,:,:,:), db(:,:,:,:)
 logical,  intent(in)    :: full
 real(dp), intent(inout) :: g(:,:,:,:), dg(:,:,:,:,:), d2g(:,:,:,:,:)
 integer :: m, k, l, id, kl

 do m = 1, 3
    id = ipack(m,m)
    if (full) then
       g(:,:,:,id) = g(:,:,:,id) + p**4
    else
       g(:,:,:,id) = g(:,:,:,id) + 4._dp*p**3*dp_
    endif
    do k = 1, 3
       if (full) then
          dg(:,:,:,id,k) = dg(:,:,:,id,k) + 4._dp*p**3*a(:,:,:,k)
       else
          dg(:,:,:,id,k) = dg(:,:,:,id,k) + 12._dp*p**2*a(:,:,:,k)*dp_ + 4._dp*p**3*da(:,:,:,k)
       endif
       do l = k, 3
          kl = ipack(k,l)
          if (full) then
             d2g(:,:,:,id,kl) = d2g(:,:,:,id,kl) + 12._dp*p**2*a(:,:,:,k)*a(:,:,:,l) + 4._dp*p**3*b(:,:,:,kl)
          else
             d2g(:,:,:,id,kl) = d2g(:,:,:,id,kl) &
                + (24._dp*p*a(:,:,:,k)*a(:,:,:,l) + 12._dp*p**2*b(:,:,:,kl))*dp_ &
                + 12._dp*p**2*(a(:,:,:,k)*da(:,:,:,l) + a(:,:,:,l)*da(:,:,:,k)) + 4._dp*p**3*db(:,:,:,kl)
          endif
       enddo
    enddo
 enddo

end subroutine add_conformal

!-----------------------------------------------------------------------
!+
!  Flat divergence of the conformal Killing form of v,
!  dv^j = Laplacian(v^j) + (1/3) d_j d_k v^k, with compact second
!  derivatives where the two directions coincide, or its transpose
!  applied to v. On a periodic mesh the operator is symmetric.
!+
!-----------------------------------------------------------------------
subroutine killing_divergence(mesh, v, dv, transpose)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: v(:,:,:,:)
 real(dp),     intent(out) :: dv(:,:,:,:)
 logical,      intent(in)  :: transpose
 real(dp), allocatable :: tmp(:,:,:)
 integer :: j, k, n, nk

 n = mesh%n
 nk = mesh_nk(mesh)
 allocate(tmp(n,n,nk))
 do j = 1, 3
    call mesh_laplacian(mesh, v(:,:,:,j), dv(:,:,:,j), transpose=transpose)
    do k = 1, 3
       call mesh_second(mesh, v(:,:,:,k), j, k, tmp, transpose=transpose)
       dv(:,:,:,j) = dv(:,:,:,j) + tmp/3._dp
    enddo
 enddo
 deallocate(tmp)

end subroutine killing_divergence

!-----------------------------------------------------------------------
!+
!  Add the conformal Killing form (Lv)^ij = d_i v^j + d_j v^i
!  - (2/3) delta_ij d_k v^k to the packed tensor s
!+
!-----------------------------------------------------------------------
subroutine add_killing(mesh, v, s)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: v(:,:,:,:)
 real(dp),     intent(inout) :: s(:,:,:,:)
 real(dp), allocatable :: d(:,:,:)
 integer :: i, j, n, nk

 n = mesh%n
 nk = mesh_nk(mesh)
 allocate(d(n,n,nk))
 do j = 1, 3
    do i = 1, 3
       call mesh_gradient(mesh, v(:,:,:,j), i, d)      ! d_i v^j
       if (i == j) then
          s(:,:,:,ipack(i,i)) = s(:,:,:,ipack(i,i)) + 2._dp*d
          s(:,:,:,1) = s(:,:,:,1) - 2._dp*d/3._dp
          s(:,:,:,4) = s(:,:,:,4) - 2._dp*d/3._dp
          s(:,:,:,6) = s(:,:,:,6) - 2._dp*d/3._dp
       else
          s(:,:,:,ipack(i,j)) = s(:,:,:,ipack(i,j)) + d
       endif
    enddo
 enddo
 deallocate(d)

end subroutine add_killing

!-----------------------------------------------------------------------
!+
!  Add to gv the transpose of the conformal Killing form applied to the
!  packed symmetric tensor t: -2 d_i t_ij + (2/3) d_j t_kk, with the
!  derivatives those that summation by parts gives
!+
!-----------------------------------------------------------------------
subroutine add_killing_transpose(mesh, t, gv)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: t(:,:,:,:)
 real(dp),     intent(inout) :: gv(:,:,:,:)
 real(dp), allocatable :: d(:,:,:), tr(:,:,:)
 integer :: i, j, n, nk

 n = mesh%n
 nk = mesh_nk(mesh)
 allocate(d(n,n,nk), tr(n,n,nk))
 tr = t(:,:,:,1) + t(:,:,:,4) + t(:,:,:,6)
 do j = 1, 3
    do i = 1, 3
       call mesh_gradient_adjoint(mesh, t(:,:,:,ipack(i,j)), i, d)
       gv(:,:,:,j) = gv(:,:,:,j) - 2._dp*d
    enddo
    call mesh_gradient_adjoint(mesh, tr, j, d)
    gv(:,:,:,j) = gv(:,:,:,j) + 2._dp*d/3._dp
 enddo
 deallocate(d, tr)

end subroutine add_killing_transpose

!-----------------------------------------------------------------------
!+
!  The kernel inputs along the row (:,j,k) of the mesh, as z(i,q) with
!  the inputs q in the order metric, its first and second derivatives,
!  divergence of the momentum, momentum
!+
!-----------------------------------------------------------------------
pure subroutine gather_row(g, dg, d2g, dv, mom, j, k, z)
 real(dp), intent(in)  :: g(:,:,:,:), dg(:,:,:,:,:), d2g(:,:,:,:,:), dv(:,:,:,:), mom(:,:,:,:)
 integer,  intent(in)  :: j, k
 real(dp), intent(out) :: z(:,:)
 integer :: ic, l

 do ic = 1, 6
    z(:,ic) = g(:,j,k,ic)
    do l = 1, 3
       z(:,6*l + ic) = dg(:,j,k,ic,l)
    enddo
    do l = 1, 6
       z(:,18 + 6*l + ic) = d2g(:,j,k,ic,l)
    enddo
    z(:,63 + ic) = mom(:,j,k,ic)
 enddo
 z(:,61:63) = dv(:,j,k,:)

end subroutine gather_row

!-----------------------------------------------------------------------
!+
!  The reverse of gather_row: store kernel inputs along a row
!+
!-----------------------------------------------------------------------
pure subroutine scatter_row(z, j, k, g, dg, d2g, dv, mom)
 real(dp), intent(in)    :: z(:,:)
 integer,  intent(in)    :: j, k
 real(dp), intent(inout) :: g(:,:,:,:), dg(:,:,:,:,:), d2g(:,:,:,:,:), dv(:,:,:,:), mom(:,:,:,:)
 integer :: ic, l

 do ic = 1, 6
    g(:,j,k,ic) = z(:,ic)
    do l = 1, 3
       dg(:,j,k,ic,l) = z(:,6*l + ic)
    enddo
    do l = 1, 6
       d2g(:,j,k,ic,l) = z(:,18 + 6*l + ic)
    enddo
    mom(:,j,k,ic) = z(:,63 + ic)
 enddo
 dv(:,j,k,:) = z(:,61:63)

end subroutine scatter_row

!-----------------------------------------------------------------------
!+
!  Inverse of the packed symmetric matrix g applied to p
!+
!-----------------------------------------------------------------------
pure function raise(g, p) result(pup)
 real(dp), intent(in) :: g(6), p(3)
 real(dp) :: pup(3), c(6), det

 c(1) = g(4)*g(6) - g(5)**2
 c(2) = g(3)*g(5) - g(2)*g(6)
 c(3) = g(2)*g(5) - g(3)*g(4)
 c(4) = g(1)*g(6) - g(3)**2
 c(5) = g(2)*g(3) - g(1)*g(5)
 c(6) = g(1)*g(4) - g(2)**2
 det  = g(1)*c(1) + g(2)*c(2) + g(3)*c(3)
 pup(1) = (c(1)*p(1) + c(2)*p(2) + c(3)*p(3))/det
 pup(2) = (c(2)*p(1) + c(4)*p(2) + c(5)*p(3))/det
 pup(3) = (c(3)*p(1) + c(5)*p(2) + c(6)*p(3))/det

end function raise

!-----------------------------------------------------------------------
!+
!  Energy e = sqrt(m^2 + g^ij p_i p_j) of particle a in the metric
!  interpolated to its position, the contravariant momentum pup, the
!  derivatives dedg of e with respect to the packed metric there and the
!  gradient dgx of the interpolated metric
!+
!-----------------------------------------------------------------------
subroutine particle_energy(st, a, e, pup, dedg, dgx)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: a
 real(dp),      intent(out) :: e, pup(3), dedg(6), dgx(3,6)
 real(dp) :: gx(6)
 integer  :: i, j

 call interpolate(st%mesh, st%x(:,a), 6, st%g, gx, dgx, body_width(st, a))
 pup = raise(gx, st%p(:,a))
 e   = sqrt(st%m(a)**2 + dot_product(pup, st%p(:,a)))
 do j = 1, 3
    do i = 1, j
       dedg(ipack(i,j)) = -wpack(ipack(i,j))*pup(i)*pup(j)/(2._dp*e)
    enddo
 enddo

end subroutine particle_energy

!-----------------------------------------------------------------------
!+
!  out_i = sum_j g_ij v_j + sum_jk dg_ij,k t^jk for the packed metric g,
!  its derivatives dg, the vector v and the packed tensor t
!+
!-----------------------------------------------------------------------
subroutine contract_metric(g, dg, v, t, out)
 real(dp), intent(in)  :: g(:,:,:,:), dg(:,:,:,:,:), v(:,:,:,:), t(:,:,:,:)
 real(dp), intent(out) :: out(:,:,:,:)
 integer :: i, j, k

 out = 0._dp
 do i = 1, 3
    do j = 1, 3
       out(:,:,:,i) = out(:,:,:,i) + g(:,:,:,ipack(i,j))*v(:,:,:,j)
       do k = 1, 3
          out(:,:,:,i) = out(:,:,:,i) + dg(:,:,:,ipack(i,j),k)*t(:,:,:,ipack(j,k))
       enddo
    enddo
 enddo

end subroutine contract_metric

!-----------------------------------------------------------------------
!+
!  Add to out_i the mesh divergence d_k (sum_j g_ij t^jk) of the product
!  of the packed metric g and the packed tensor t; w is work space
!+
!-----------------------------------------------------------------------
subroutine add_product_divergence(mesh, g, t, w, out)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: g(:,:,:,:), t(:,:,:,:)
 real(dp),     intent(out)   :: w(:,:,:,:)
 real(dp),     intent(inout) :: out(:,:,:,:)
 integer :: i, j, k

 do i = 1, 3
    do k = 1, 3
       w(:,:,:,1) = 0._dp
       do j = 1, 3
          w(:,:,:,1) = w(:,:,:,1) + g(:,:,:,ipack(i,j))*t(:,:,:,ipack(j,k))
       enddo
       call mesh_gradient(mesh, w(:,:,:,1), k, w(:,:,:,2), fall_gp)
       out(:,:,:,i) = out(:,:,:,i) + w(:,:,:,2)
    enddo
 enddo

end subroutine add_product_divergence

!-----------------------------------------------------------------------
!+
!  Add to out the coefficient in q_transpose of the metric entry (i,j):
!  e_i dv^j - sum_k (d_k e_i) P^jk, with de(:,:,:,i,k) = d_k e_i from
!  summation by parts
!+
!-----------------------------------------------------------------------
pure subroutine add_metric_entry(e, dv, de, pp, i, j, out)
 real(dp), intent(in)    :: e(:,:,:,:), dv(:,:,:,:), de(:,:,:,:,:), pp(:,:,:,:)
 integer,  intent(in)    :: i, j
 real(dp), intent(inout) :: out(:,:,:)
 integer :: k

 out = out + e(:,:,:,i)*dv(:,:,:,j)
 do k = 1, 3
    out = out - de(:,:,:,i,k)*pp(:,:,:,ipack(j,k))
 enddo

end subroutine add_metric_entry

!-----------------------------------------------------------------------
!+
!  Transpose of the dependence of q on the metric, its derivatives and
!  the momentum, for the coefficient e of q. Adds to the coefficients gh
!  of the packed metric and wdg of its derivatives; returns cq, the
!  coefficient of the part of the momentum differentiated analytically
!  (V and the holes), and cp, that of the free part P (both full
!  tensors), and replaces e by its coefficient g e of dv. P is the
!  field momentum pim. de is work space.
!+
!-----------------------------------------------------------------------
subroutine q_transpose(st, e, gh, wdg, cq, cp, de)
 type(admtt_t), intent(in)    :: st
 real(dp),      intent(inout) :: e(:,:,:,:), gh(:,:,:,:), wdg(:,:,:,:,:)
 real(dp),      intent(out)   :: cq(:,:,:,:), cp(:,:,:,:), de(:,:,:,:,:)
 integer :: a, b, i, j, k

 do i = 1, 3
    do k = 1, 3
       call mesh_gradient_adjoint(st%mesh, e(:,:,:,i), k, de(:,:,:,i,k), fall_gp)
    enddo
 enddo
 cq = 0._dp; cp = 0._dp
 do b = 1, 3
    do a = 1, b
       ! metric: e_i dv^j - (d_k e_i) P^jk at entries (a,b) and (b,a)
       call add_metric_entry(e, st%dv, de, st%pp, a, b, gh(:,:,:,ipack(a,b)))
       if (a /= b) call add_metric_entry(e, st%dv, de, st%pp, b, a, gh(:,:,:,ipack(a,b)))
       do k = 1, 3
          ! metric derivatives: e_i (pi - P)^jk
          wdg(:,:,:,ipack(a,b),k) = wdg(:,:,:,ipack(a,b),k) + e(:,:,:,a)*(st%mom(:,:,:,ipack(b,k)) - st%pp(:,:,:,ipack(b,k)))
          if (a /= b) wdg(:,:,:,ipack(a,b),k) = wdg(:,:,:,ipack(a,b),k) &
                      + e(:,:,:,b)*(st%mom(:,:,:,ipack(a,k)) - st%pp(:,:,:,ipack(a,k)))
       enddo
       ! momentum: symmetrised coefficients of the entries (a,b)
       do i = 1, 3
          cq(:,:,:,ipack(a,b)) = cq(:,:,:,ipack(a,b)) &
             + 0.5_dp*e(:,:,:,i)*(st%dg(:,:,:,ipack(i,a),b) + st%dg(:,:,:,ipack(i,b),a))
          cp(:,:,:,ipack(a,b)) = cp(:,:,:,ipack(a,b)) &
             - 0.5_dp*(st%g(:,:,:,ipack(i,a))*de(:,:,:,i,b) + st%g(:,:,:,ipack(i,b))*de(:,:,:,i,a))
       enddo
    enddo
 enddo
 ! coefficient of dv
 de(:,:,:,:,1) = e
 do j = 1, 3
    e(:,:,:,j) = 0._dp
    do i = 1, 3
       e(:,:,:,j) = e(:,:,:,j) + st%g(:,:,:,ipack(i,j))*de(:,:,:,i,1)
    enddo
 enddo

end subroutine q_transpose

!-----------------------------------------------------------------------
!+
!  Constraints con = (H, -H_i) per unit volume, including the cloud
!  particles, for the current psi, v and free data. The conformal
!  factor, metric, momentum and their derivatives are left in st.
!+
!-----------------------------------------------------------------------
subroutine admtt_residual(st, con)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(out)   :: con(:,:,:,:)
 real(dp) :: z(st%mesh%n,ninput), zi(ninput), ci(4), e, pup(3), dedg(6), dgx(3,6)
 integer  :: i, j, k, a, n, ic, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 call set_split(st)
 ! covered nodes take the values of the nodes that cover them, so that
 ! the fields are regular there
 call mesh_restrict(st%mesh, st%psi)
 do ic = 1, 3
    call mesh_restrict(st%mesh, st%v(:,:,:,ic))
 enddo
 do ic = 1, 6
    call mesh_restrict(st%mesh, st%h(:,:,:,ic))
    call mesh_restrict(st%mesh, st%pim(:,:,:,ic))
 enddo
 st%ps = 0._dp; st%dps = 0._dp; st%d2ps = 0._dp
 do a = 1, st%nb
    if (st%hole(a)) call add_singular(st%mesh, st%tab%s, st%x(:,a), st%trumpet(a), st%m(a), hole_scale(st, a), &
                                      .false., hole_coef(st, a), st%ps, st%dps, st%d2ps)
 enddo
 call scalar_derivs(st%mesh, st%psi, st%dpf, st%d2pf)
 st%pf   = 1._dp + st%ps + st%psi
 st%dpf  = st%dpf + st%dps
 st%d2pf = st%d2pf + st%d2ps
 ! the masked field M h and M pim
 call set_mask(st)
 do ic = 1, 6
    st%g(:,:,:,ic)  = st%mask*st%h(:,:,:,ic)
    st%pp(:,:,:,ic) = st%mask*st%pim(:,:,:,ic)
 enddo
 call tensor_derivs(st%mesh, st%g, st%dg, st%d2g)
 call add_conformal(st%pf, st%dpf, st%d2pf, st%pf, st%dpf, st%d2pf, .true., st%g, st%dg, st%d2g)
 st%mom = st%pp
 call add_killing(st%mesh, st%v, st%mom)
 call killing_divergence(st%mesh, st%v, st%dv, .false.)
 call set_momentum_singular(st)
 if (st%anymom) then
    ! Psi^-4 X without its transverse-traceless part, which belongs to pim
    ! (except where it is left out near a trumpet), and the divergence of
    ! Psi^-4 X away from the holes
    do ic = 1, 6
       st%w6(:,:,:,ic,4) = st%xs(:,:,:,ic)/st%pf**4
    enddo
    do ic = 1, 6
       st%w6(:,:,:,ic,5) = (1._dp - st%chi)*st%w6(:,:,:,ic,4)
    enddo
    call project(st, st%w6(:,:,:,:,5), power_pim)
    st%mom = st%mom + st%w6(:,:,:,:,4) - st%w6(:,:,:,:,5)
    do j = 1, 3
       st%dv(:,:,:,j) = st%dv(:,:,:,j) + st%rs(:,:,:,j)/st%pf**4
       do k = 1, 3
          st%dv(:,:,:,j) = st%dv(:,:,:,j) - 4._dp*st%dpf(:,:,:,k)*st%xs(:,:,:,ipack(j,k))/st%pf**5
       enddo
    enddo
 endif
 ! q = g dv + dg (pi - P) + D(g P) with P = M pim
 st%w6(:,:,:,:,3) = st%mom - st%pp
 call contract_metric(st%g, st%dg, st%dv, st%w6(:,:,:,:,3), st%q)
 call add_product_divergence(st%mesh, st%g, st%pp, st%w1, st%q)
 !$omp parallel do default(shared) private(i,j,k,z,zi,ci)
 do k = 1, nk
    do j = 1, n
       call gather_row(st%g, st%dg, st%d2g, st%q, st%mom, j, k, z)
       do i = 1, n
          zi = z(i,:)
          call admtt_constraints(zi(1:6), zi(7:24), zi(25:60), zi(61:63), zi(64:69), ci)
          con(i,j,k,:) = ci
       enddo
    enddo
 enddo
 !$omp end parallel do
 call remove_own_cross(st, con(:,:,:,1))
 do a = 1, st%nb
    if (st%hole(a)) cycle
    call particle_energy(st, a, e, pup, dedg, dgx)
    call deposit(st%mesh, st%x(:,a), 4, (/e, -st%p(:,a)/), con, body_width(st, a))
 enddo
 call mask_covered(st%mesh, con)

end subroutine admtt_residual

!-----------------------------------------------------------------------
!+
!  Store the Jacobian of the constraint densities at every mesh point,
!  for the metric and momentum left in st by admtt_residual
!+
!-----------------------------------------------------------------------
subroutine admtt_set_jacobian(st)
 type(admtt_t), intent(inout) :: st
 real(dp) :: z(st%mesh%n,ninput), zi(ninput), ji(4,ninput)
 integer  :: i, j, k, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 !$omp parallel do default(shared) private(i,j,k,z,zi,ji)
 do k = 1, nk
    do j = 1, n
       call gather_row(st%g, st%dg, st%d2g, st%q, st%mom, j, k, z)
       do i = 1, n
          zi = z(i,:)
          call admtt_jacobian(zi(1:6), zi(7:24), zi(25:60), zi(61:63), zi(64:69), ji)
          st%jac(i,:,:,j,k) = ji
       enddo
    enddo
 enddo
 !$omp end parallel do

end subroutine admtt_set_jacobian

!-----------------------------------------------------------------------
!+
!  Changes dcon of the constraints and dc of the mass conditions of the
!  holes for small changes dpsi, dvv, dalpha of psi, V and the charges
!  about the state for which the Jacobian is stored
!+
!-----------------------------------------------------------------------
subroutine admtt_linearised(st, dpsi, dvv, dalpha, dcon, dc)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: dpsi(:,:,:), dvv(:,:,:,:), dalpha(st%nb)
 real(dp),      intent(out)   :: dcon(:,:,:,:), dc(st%nb)
 real(dp) :: z(st%mesh%n,ninput), e, pup(3), dedg(6), dgx(3,6), dg(6), ddg(3,6), u(1), du(3,1), pot, grad(3), dpr
 integer  :: j, k, a, b, q, ic, n, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 ! perturbations of the kernel inputs, by the same linear maps as the inputs
 st%w6(:,:,:,:,1:2) = 0._dp
 st%wdg  = 0._dp
 st%wd2g = 0._dp
 call scalar_derivs(st%mesh, dpsi, st%a1, st%a2)
 st%a0 = dpsi
 do a = 1, st%nb
    if (has_unknown(st, a)) call add_singular(st%mesh, st%tab%s, st%x(:,a), st%trumpet(a), st%m(a), &
                                              hole_scale(st, a), .true., dalpha(a), st%a0, st%a1, st%a2)
 enddo
 call add_conformal(st%pf, st%dpf, st%d2pf, st%a0, st%a1, st%a2, .false., st%w6(:,:,:,:,1), st%wdg, st%wd2g)
 call add_killing(st%mesh, dvv, st%w6(:,:,:,:,2))
 call killing_divergence(st%mesh, dvv, st%wdv, .false.)
 if (st%anymom) then
    ! change of Psi^-4 X and of its divergence with Psi and its gradient
    do ic = 1, 6
       st%w6(:,:,:,ic,4) = -4._dp*st%a0*st%xs(:,:,:,ic)/st%pf**5
    enddo
    do ic = 1, 6
       st%w6(:,:,:,ic,5) = (1._dp - st%chi)*st%w6(:,:,:,ic,4)
    enddo
    call project(st, st%w6(:,:,:,:,5), power_pim)
    st%w6(:,:,:,:,2) = st%w6(:,:,:,:,2) + st%w6(:,:,:,:,4) - st%w6(:,:,:,:,5)
    do j = 1, 3
       st%wdv(:,:,:,j) = st%wdv(:,:,:,j) - 4._dp*st%a0*st%rs(:,:,:,j)/st%pf**5
       do k = 1, 3
          st%wdv(:,:,:,j) = st%wdv(:,:,:,j) + (20._dp*st%a0*st%dpf(:,:,:,k)/st%pf**6 &
                          - 4._dp*st%a1(:,:,:,k)/st%pf**5)*st%xs(:,:,:,ipack(j,k))
       enddo
    enddo
 endif
 ! change of q = g dv + dg (pi - pim) + D(g pim), with pim fixed
 call contract_metric(st%w6(:,:,:,:,1), st%wdg, st%dv, st%mom - st%pp, st%wq)
 call contract_metric(st%g, st%dg, st%wdv, st%w6(:,:,:,:,2), st%wt(:,:,:,1:3,2))
 st%wq = st%wq + st%wt(:,:,:,1:3,2)
 call add_product_divergence(st%mesh, st%w6(:,:,:,:,1), st%pp, st%w1, st%wq)
 !$omp parallel do default(shared) private(j,k,q,ic,z)
 do k = 1, nk
    do j = 1, n
       call gather_row(st%w6(:,:,:,:,1), st%wdg, st%wd2g, st%wq, st%w6(:,:,:,:,2), j, k, z)
       dcon(:,j,k,:) = 0._dp
       do q = 1, ninput
          do ic = 1, 4
             dcon(:,j,k,ic) = dcon(:,j,k,ic) + st%jac(:,ic,q,j,k)*z(:,q)
          enddo
       enddo
    enddo
 enddo
 !$omp end parallel do
 ! the product taken out of the constraint changes with the scales
 do a = 1, st%nb
    if (scaled(st, a) .and. dalpha(a) /= 0._dp) dcon(:,:,:,1) = dcon(:,:,:,1) + dalpha(a)*st%dsq(:,:,:,a)
 enddo
 ! the energy of each cloud particle changes with the metric at its position
 do a = 1, st%nb
    if (st%hole(a)) cycle
    call particle_energy(st, a, e, pup, dedg, dgx)
    call interpolate(st%mesh, st%x(:,a), 6, st%w6(:,:,:,:,1), dg, ddg, body_width(st, a))
    call deposit(st%mesh, st%x(:,a), 1, (/dot_product(dedg, dg)/), dcon, body_width(st, a))
 enddo
 ! mass conditions of the holes
 st%w1(:,:,:,3) = dpsi
 do a = 1, st%nb
    dc(a) = dalpha(a)
    if (.not.has_unknown(st, a)) cycle
    call interpolate(st%mesh, st%x(:,a), 1, st%w1(:,:,:,3:3), u, du, body_width(st, a))
    ! change of Psi_reg, then of the condition
    dpr = u(1) + dalpha(a)*own_response(st, a)
    do b = 1, st%nb
       if (b == a .or. .not.has_unknown(st, b)) cycle
       call pair_field(st, b, st%x(:,a), .true., pot, grad)
       dpr = dpr + dalpha(b)*pot
    enddo
    dc(a) = dalpha(a)*dcdalpha(st, a) + st%cpsi(a)*dpr
 enddo
 call mask_covered(st%mesh, dcon)

end subroutine admtt_linearised

!-----------------------------------------------------------------------
!+
!  Derivative of the condition of hole a with respect to its own
!  unknown at fixed regular conformal factor
!+
!-----------------------------------------------------------------------
pure real(dp) function dcdalpha(st, a)
 type(admtt_t), intent(in) :: st
 integer,       intent(in) :: a
 real(dp) :: q

 dcdalpha = 0._dp
 if (scaled(st, a)) return
 q = dot_product(st%pup(:,a), st%p(:,a))
 dcdalpha = st%preg(a) - q/(8._dp*st%alpha(a)**2*st%preg(a))

end function dcdalpha

!-----------------------------------------------------------------------
!+
!  Derivatives of q = g^ij p_i p_j with respect to the packed metric,
!  for contravariant momentum pup
!+
!-----------------------------------------------------------------------
pure function dqdh(pup) result(dq)
 real(dp), intent(in) :: pup(3)
 real(dp) :: dq(6)
 integer  :: i, j

 do j = 1, 3
    do i = 1, j
       dq(ipack(i,j)) = -wpack(ipack(i,j))*pup(i)*pup(j)
    enddo
 enddo

end function dqdh

!-----------------------------------------------------------------------
!+
!  Derivatives per unit volume of W, plus the mass conditions of the
!  holes times their multipliers mu, for multipliers lam = (N, N^i) of
!  the constraints, at the state for which the Jacobian is stored:
!  gpsi, gv and galpha with respect to psi, V and the charges, gh with
!  respect to the packed metric (hence the masked field M h) and gpi with
!  respect to the packed momentum (hence M pim). As a map from (lam, mu) to (gpsi, gv,
!  galpha) this is the transpose of admtt_linearised. The
!  derivatives with respect to Psi and its first and second derivatives
!  at each node are left in st%a0, st%a1, st%a2.
!+
!-----------------------------------------------------------------------
subroutine admtt_transpose(st, lam, mu, gpsi, gv, gh, gpi, galpha)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(in)    :: lam(:,:,:,:), mu(st%nb)
 real(dp),      intent(out)   :: gpsi(:,:,:), gv(:,:,:,:), gh(:,:,:,:), gpi(:,:,:,:), galpha(st%nb)
 real(dp) :: z(st%mesh%n,ninput), e, pup(3), dedg(6), dgx(3,6), lamx(4), dlamx(3,4), m0, mg(3), pot, grad(3)
 integer  :: j, k, l, m, a, b, q, ic, n, id, kl, nk

 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 !$omp parallel do default(shared) private(j,k,q,ic,z)
 do k = 1, nk
    do j = 1, n
       z = 0._dp
       do q = 1, ninput
          do ic = 1, 4
             z(:,q) = z(:,q) + lam(:,j,k,ic)*st%jac(:,ic,q,j,k)
          enddo
       enddo
       call scatter_row(z, j, k, gh, st%wdg, st%wd2g, st%wdv, gpi)
    enddo
 enddo
 !$omp end parallel do
 ! q depends on the metric, its derivatives and the momentum: wt(1) and
 ! wt(2) are the coefficients of pi - pim and of pim through q, and wdv
 ! becomes the coefficient of dv
 call q_transpose(st, st%wdv, gh, st%wdg, st%wt(:,:,:,:,1), st%wt(:,:,:,:,2), st%de)
 ! coefficient of the analytic momentum of the holes, which enters pi and
 ! pi - pim less its transverse-traceless part
 if (any(st%hole)) then
    do ic = 1, 6
       st%cps(:,:,:,ic) = gpi(:,:,:,ic)/wpack(ic) + st%wt(:,:,:,ic,1)
    enddo
    st%lcps = st%cps
    call project(st, st%lcps, power_pim, .true.)
    do ic = 1, 6
       st%cps(:,:,:,ic) = st%cps(:,:,:,ic) - (1._dp - st%chi)*st%lcps(:,:,:,ic)
    enddo
 endif

 ! cloud particles: N E_a depends on the metric at the particle
 do a = 1, st%nb
    if (st%hole(a)) cycle
    call particle_energy(st, a, e, pup, dedg, dgx)
    call interpolate(st%mesh, st%x(:,a), 4, lam, lamx, dlamx, body_width(st, a), .true.)
    call deposit(st%mesh, st%x(:,a), 6, lamx(1)*dedg, gh, body_width(st, a), .true.)
 enddo

 ! Psi enters the diagonal of the metric and of its derivatives as Psi^4:
 ! the transpose of add_conformal
 st%a0 = 0._dp; st%a1 = 0._dp; st%a2 = 0._dp
 do m = 1, 3
    id = ipack(m,m)
    st%a0 = st%a0 + 4._dp*st%pf**3*gh(:,:,:,id)
    do k = 1, 3
       st%a0 = st%a0 + 12._dp*st%pf**2*st%dpf(:,:,:,k)*st%wdg(:,:,:,id,k)
       st%a1(:,:,:,k) = st%a1(:,:,:,k) + 4._dp*st%pf**3*st%wdg(:,:,:,id,k)
       do l = k, 3
          kl = ipack(k,l)
          st%a0 = st%a0 + (24._dp*st%pf*st%dpf(:,:,:,k)*st%dpf(:,:,:,l) &
                         + 12._dp*st%pf**2*st%d2pf(:,:,:,kl))*st%wd2g(:,:,:,id,kl)
          st%a1(:,:,:,l) = st%a1(:,:,:,l) + 12._dp*st%pf**2*st%dpf(:,:,:,k)*st%wd2g(:,:,:,id,kl)
          st%a1(:,:,:,k) = st%a1(:,:,:,k) + 12._dp*st%pf**2*st%dpf(:,:,:,l)*st%wd2g(:,:,:,id,kl)
          st%a2(:,:,:,kl) = st%a2(:,:,:,kl) + 4._dp*st%pf**3*st%wd2g(:,:,:,id,kl)
       enddo
    enddo
 enddo
 ! Psi and its gradient also enter the momentum of the holes, Psi^-4 X
 ! without its transverse-traceless part, and its divergence
 if (st%anymom) then
    do ic = 1, 6
       st%a0 = st%a0 - 4._dp*wpack(ic)*st%xs(:,:,:,ic)*st%cps(:,:,:,ic)/st%pf**5
    enddo
    do j = 1, 3
       st%a0 = st%a0 - 4._dp*st%rs(:,:,:,j)*st%wdv(:,:,:,j)/st%pf**5
       do k = 1, 3
          st%a0 = st%a0 + 20._dp*st%dpf(:,:,:,k)*st%xs(:,:,:,ipack(j,k))*st%wdv(:,:,:,j)/st%pf**6
          st%a1(:,:,:,k) = st%a1(:,:,:,k) - 4._dp*st%xs(:,:,:,ipack(j,k))*st%wdv(:,:,:,j)/st%pf**5
       enddo
    enddo
 endif
 call scalar_derivs_transpose(st%mesh, st%a0, st%a1, st%a2, st%w1, gpsi)

 ! holes: the charges enter through the singular part of Psi, and the mass
 ! conditions involve psi and h at the holes and the charges of all the holes
 do a = 1, st%nb
    galpha(a) = mu(a)
    if (.not.has_unknown(st, a)) cycle
    st%w1(:,:,:,3) = 0._dp
    call deposit(st%mesh, st%x(:,a), 1, (/mu(a)*st%cpsi(a)*st%mesh%dx**3/), st%w1(:,:,:,3:3), body_width(st, a), .true.)
    gpsi = gpsi + st%w1(:,:,:,3)
    call deposit(st%mesh, st%x(:,a), 6, mu(a)*st%cq(a)*st%mesh%dx**3*dqdh(st%pup(:,a)), gh, body_width(st, a), .true.)
    call singular_moments(st, a, .true., m0, mg)
    ! the hole's own long-range field contributes to its regular conformal factor
    galpha(a) = m0 + mu(a)*(dcdalpha(st, a) + st%cpsi(a)*own_response(st, a))
    ! and through the product taken out of the Hamiltonian constraint
    if (scaled(st, a)) galpha(a) = galpha(a) + sum(lam(:,:,:,1)*st%dsq(:,:,:,a))
    do b = 1, st%nb
       if (b == a .or. .not.has_unknown(st, b)) cycle
       call pair_field(st, a, st%x(:,b), .true., pot, grad)
       galpha(a) = galpha(a) + mu(b)*st%cpsi(b)*pot
    enddo
 enddo

 ! h enters the metric directly: the transpose of tensor_derivs
 do ic = 1, 6
    do k = 1, 3
       st%w1(:,:,:,1) = -st%wdg(:,:,:,ic,k)
       do l = k, 3
          call mesh_gradient_adjoint(st%mesh, st%wd2g(:,:,:,ic,ipack(k,l)), l, st%w1(:,:,:,2), fall_dh)
          st%w1(:,:,:,1) = st%w1(:,:,:,1) + st%w1(:,:,:,2)
       enddo
       call mesh_gradient_adjoint(st%mesh, st%w1(:,:,:,1), k, st%w1(:,:,:,2))
       gh(:,:,:,ic) = gh(:,:,:,ic) + st%w1(:,:,:,2)
    enddo
 enddo

 ! V enters through the momentum and through its divergence
 call killing_divergence(st%mesh, st%wdv, gv, .true.)
 do ic = 1, 6
    st%w6(:,:,:,ic,3) = gpi(:,:,:,ic)/wpack(ic) + st%wt(:,:,:,ic,1)    ! the full tensor
 enddo
 call add_killing_transpose(st%mesh, st%w6(:,:,:,:,3), gv)

 ! the field momentum pim enters pi and P
 do ic = 1, 6
    gpi(:,:,:,ic) = gpi(:,:,:,ic) + wpack(ic)*st%wt(:,:,:,ic,2)
 enddo

end subroutine admtt_transpose

!-----------------------------------------------------------------------
!+
!  Copy between the vector of unknowns of the solvers and its parts: a
!  four-component field (without its mean on a periodic mesh) and one
!  number per body
!+
!-----------------------------------------------------------------------
pure subroutine unpack_vector(n, nk, nb, periodic, u, f, c)
 integer,  intent(in)  :: n, nk, nb
 logical,  intent(in)  :: periodic
 real(dp), intent(in)  :: u(4*n**2*nk + nb)
 real(dp), intent(out) :: f(n,n,nk,4), c(nb)

 f = reshape(u(1:4*n**2*nk), (/n, n, nk, 4/))
 if (periodic) call remove_mean(f)
 c = u(4*n**2*nk+1:)

end subroutine unpack_vector

!-----------------------------------------------------------------------
!+
!  Preconditioned linearised constraints acting on the vector of
!  changes of (psi, V, alpha), for the linear solver of each Newton
!  iteration
!+
!-----------------------------------------------------------------------
subroutine jacobian_func(nu, ctx, u, f)
 integer,  intent(in)    :: nu
 class(*), intent(inout) :: ctx
 real(dp), intent(in)    :: u(nu)
 real(dp), intent(out)   :: f(nu)
 real(dp), allocatable :: da(:)
 integer :: nf

 select type(ctx)
 type is (admtt_t)
    nf = 4*ctx%mesh%n**2*mesh_nk(ctx%mesh)
    allocate(da(ctx%nb))
    ctx%ncalls(1) = ctx%ncalls(1) + 1
    call unpack_vector(ctx%mesh%n, mesh_nk(ctx%mesh), ctx%nb, ctx%mesh%periodic, u, ctx%w4(:,:,:,:,1), da)
    call admtt_linearised(ctx, ctx%w4(:,:,:,1,1), ctx%w4(:,:,:,2:4,1), da, ctx%w4(:,:,:,:,2), f(nf+1:))
    call precondition(ctx, .false., ctx%w4(:,:,:,:,2), ctx%wp)
    call covered_identity(ctx%mesh, ctx%mesh%n, mesh_nk(ctx%mesh), u, ctx%wp)
    f(1:nf) = reshape(ctx%wp, (/nf/))
 end select

end subroutine jacobian_func

!-----------------------------------------------------------------------
!+
!  Preconditioned transpose operator acting on the vector of lapse,
!  shift and multipliers of the holes, for the linear solver
!+
!-----------------------------------------------------------------------
subroutine adjoint_func(nu, ctx, u, f)
 integer,  intent(in)    :: nu
 class(*), intent(inout) :: ctx
 real(dp), intent(in)    :: u(nu)
 real(dp), intent(out)   :: f(nu)
 real(dp), allocatable :: mu(:)
 integer :: nf

 select type(ctx)
 type is (admtt_t)
    nf = 4*ctx%mesh%n**2*mesh_nk(ctx%mesh)
    allocate(mu(ctx%nb))
    ctx%ncalls(2) = ctx%ncalls(2) + 1
    call unpack_vector(ctx%mesh%n, mesh_nk(ctx%mesh), ctx%nb, ctx%mesh%periodic, u, ctx%w4(:,:,:,:,1), mu)
    call mask_covered(ctx%mesh, ctx%w4(:,:,:,:,1))
    call admtt_transpose(ctx, ctx%w4(:,:,:,:,1), mu, ctx%w4(:,:,:,1,2), ctx%w4(:,:,:,2:4,2), &
                         ctx%w6(:,:,:,:,1), ctx%w6(:,:,:,:,2), f(nf+1:))
    call precondition(ctx, .true., ctx%w4(:,:,:,:,2), ctx%wp)
    call covered_identity(ctx%mesh, ctx%mesh%n, mesh_nk(ctx%mesh), u, ctx%wp)
    f(1:nf) = reshape(ctx%wp, (/nf/))
 end select

end subroutine adjoint_func

!-----------------------------------------------------------------------
!+
!  Solve the constraints for psi, V and the charges of the holes by
!  Newton's method, then the transposed linear problem for the
!  departures of the lapse and shift from (1, 0) and the multipliers of
!  the holes. The values already in st are the starting guess. The
!  constraints are converged when the root-mean-square preconditioned
!  residual, an estimate of the error of the unknowns, is below st%tol.
!  ierr /= 0 if either solve fails to converge.
!+
!-----------------------------------------------------------------------
subroutine admtt_solve(st, ierr)
 type(admtt_t), intent(inout) :: st
 integer,       intent(out)   :: ierr
 integer, parameter :: mrestart = 30, maxnewton = 20
 real(dp), allocatable :: u(:), b(:), f(:,:,:,:), c(:), f4(:)
 real(dp) :: fnorm, fold, tol, lintol, ec, dec(3)
 integer  :: n, nf, nu, niter, ierrlin, it, nk

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 nf = 4*n**2*nk
 nu = nf + st%nb
 allocate(u(nu), b(nu), f(n,n,nk,4), c(st%nb), f4(nu))
 if (any(st%hole .and. st%trumpet) .and. any(st%hole .and. .not.st%trumpet)) &
    error stop 'admtt_solve: wormholes and trumpets cannot be mixed'
 ! a wormhole starts with the charge of an isolated one; other bodies have none
 where (st%hole .and. .not.st%trumpet .and. st%alpha <= 0._dp) st%alpha = st%m
 ! a trumpet with a scale starts with that of an isolated one
 where (st%hole .and. st%trumpet .and. st%trumpet_scale .and. st%alpha <= 0._dp) st%alpha = 1._dp
 where (.not.st%hole .or. (st%trumpet .and. .not.st%trumpet_scale)) st%alpha = 0._dp
 tol  = st%tol*sqrt(real(nu, dp))
 fold = huge(fold)
 ierr = 1
 do it = 1, maxnewton + 1
    call admtt_residual(st, f)
    call admtt_hole_residual(st, b(nf+1:))
    st%energy = sum(f(:,:,:,1))*st%mesh%dx**3
    if (.not.st%mesh%periodic) call isolated_energy(st, st%energy, st%w4(:,:,:,1,1))
    call admtt_set_jacobian(st)
    call precondition(st, .false., f, st%wp)
    b(1:nf) = reshape(st%wp, (/nf/))
    fnorm = sqrt(dot_product(b, b))
    if (st%verbose) write(*,'(a,i3,a,es10.3,a,f9.4)') ' newton ', it, ' residual ', fnorm/sqrt(real(nu, dp)), &
                              ' smallest Psi ', minval(st%pf)
    if (fnorm < tol) then
       ierr = 0
       exit
    endif
    ! give up if the iteration has stalled, as it does when the tolerance
    ! is below the round-off of the residual
    if (it > maxnewton .or. (it > 2 .and. fnorm > 0.5_dp*fold)) exit
    fold = fnorm
    ! Newton correction, solved only as accurately as is useful
    lintol = max(min(1.e-2_dp, 0.3_dp*tol/fnorm), 1.e-12_dp)
    b = -b
    u = 0._dp
    call gmres(nu, jacobian_func, st, b, u, lintol, st%maxit, mrestart, niter, ierrlin)
    if (st%verbose) write(*,'(a,i4,a,es10.3)') '   linear iterations ', niter, ' to ', lintol
    call unpack_vector(n, nk, st%nb, st%mesh%periodic, u, f, c)
    st%psi   = st%psi + f(:,:,:,1)
    st%v     = st%v   + f(:,:,:,2:4)
    st%alpha = st%alpha + c
 enddo

 ! the confining energy of the field inside the trumpets
 call confine_energy(st, 0, ec, dec)
 st%energy = st%energy + ec

 ! lapse, shift and multipliers of the holes. On a periodic mesh the
 ! unknowns are their departures from lapse 1, shift 0 and no
 ! multipliers, and the source is minus the transpose applied to those;
 ! on an isolated mesh the source is minus the derivative of the
 ! Hamiltonian with respect to Psi
 if (st%mesh%periodic) then
    f = 0._dp
    f(:,:,:,1) = 1._dp
    c = 0._dp
    call admtt_transpose(st, f, c, st%w4(:,:,:,1,2), st%w4(:,:,:,2:4,2), st%w6(:,:,:,:,1), st%w6(:,:,:,:,2), b(nf+1:))
    st%w4(:,:,:,:,2) = -st%w4(:,:,:,:,2)
    b(nf+1:) = -b(nf+1:)
    f = st%lam
    f(:,:,:,1) = f(:,:,:,1) - 1._dp
    call remove_mean(f)
 else
    st%w4(:,:,:,:,2) = 0._dp
    call isolated_energy(st, ec, st%w4(:,:,:,1,2))
    b(nf+1:) = 0._dp
    f = st%lam
 endif
 call precondition(st, .true., st%w4(:,:,:,:,2), st%wp)
 b(1:nf)  = reshape(st%wp, (/nf/))
 call mask_covered(st%mesh, f)
 u(1:nf)  = reshape(f, (/nf/))
 u(nf+1:) = st%mu
 if (st%verbose) then
    ! how good the starting guess of the lapse and shift is
    call adjoint_func(nu, st, u, f4)
    st%ncalls(2) = st%ncalls(2) - 1
    write(*,'(a,es10.3)') ' lapse and shift: starting residual ', sqrt(sum((b - f4)**2)/dot_product(b, b))
 endif
 call gmres(nu, adjoint_func, st, b, u, st%tol, st%maxit, mrestart, niter, ierrlin)
 if (st%verbose) write(*,'(a,i4,a,es10.3)') '   linear iterations ', niter, ' rms source ', sqrt(dot_product(b, b)/nu)
 call unpack_vector(n, nk, st%nb, st%mesh%periodic, u, st%lam, st%mu)
 if (st%mesh%periodic) st%lam(:,:,:,1) = st%lam(:,:,:,1) + 1._dp
 ierr = max(ierr, ierrlin)
 deallocate(u, b, f, c, f4)

end subroutine admtt_solve

!-----------------------------------------------------------------------
!+
!  Linear and angular momentum (about the origin) carried by the
!  transverse-traceless field: the generators of translations and
!  rotations of (h, pim),
!
!     P_k = -sum pim^ij d_k h_ij dV ,
!     J_a = -sum [ pim^ij eps_abc x_b d_c h_ij + 2 eps_aik pim^ij h_kj ] dV ,
!
!  to be added to sum p_a and sum x_a x p_a of the particles. In a
!  periodic box the totals are conserved only as far as the mesh breaks
!  translation and rotation symmetry.
!+
!-----------------------------------------------------------------------
subroutine admtt_field_momentum(st, pf, jf)
 type(admtt_t), intent(in)  :: st
 real(dp),      intent(out) :: pf(3), jf(3)
 real(dp), parameter :: eps(3,3,3) = reshape((/ 0._dp, 0._dp, 0._dp,  0._dp, 0._dp,-1._dp,  0._dp, 1._dp, 0._dp, &
                                                0._dp, 0._dp, 1._dp,  0._dp, 0._dp, 0._dp, -1._dp, 0._dp, 0._dp, &
                                                0._dp,-1._dp, 0._dp,  1._dp, 0._dp, 0._dp,  0._dp, 0._dp, 0._dp/), &
                                             (/3,3,3/))
 real(dp), allocatable :: dh(:,:,:,:,:), xc(:,:,:,:), wv(:,:,:)
 real(dp) :: dv
 integer  :: n, ic, i, j, k, a, b, c, nk

 n  = st%mesh%n
 nk = mesh_nk(st%mesh)
 dv = st%mesh%dx**3
 allocate(dh(n,n,nk,6,3), xc(n,n,nk,3), wv(n,n,nk))
 do c = 1, 3
    do ic = 1, 6
       call mesh_gradient(st%mesh, st%h(:,:,:,ic), c, dh(:,:,:,ic,c))
    enddo
 enddo
 do k = 1, nk; do j = 1, n; do i = 1, n
    xc(i,j,k,:) = mesh_node(st%mesh, i, j, k)
    wv(i,j,k)   = mesh_weight(st%mesh, i, j, k)
 enddo; enddo; enddo
 ! orbital parts, with the weights of the packed symmetric tensors
 do c = 1, 3
    pf(c) = 0._dp
    do ic = 1, 6
       pf(c) = pf(c) - wpack(ic)*sum(wv*st%pim(:,:,:,ic)*dh(:,:,:,ic,c))*dv
    enddo
 enddo
 jf = 0._dp
 do a = 1, 3
    do b = 1, 3
       do c = 1, 3
          if (eps(a,b,c) == 0._dp) cycle
          do ic = 1, 6
             jf(a) = jf(a) - eps(a,b,c)*wpack(ic)*sum(wv*st%pim(:,:,:,ic)*xc(:,:,:,b)*dh(:,:,:,ic,c))*dv
          enddo
       enddo
    enddo
 enddo
 ! spin part, -2 eps_aik pim^ij h_kj over the full tensors
 do a = 1, 3
    do i = 1, 3
       do k = 1, 3
          if (eps(a,i,k) == 0._dp) cycle
          do j = 1, 3
             jf(a) = jf(a) - 2._dp*eps(a,i,k)*sum(wv*st%pim(:,:,:,ipack(i,j))*st%h(:,:,:,ipack(k,j)))*dv
          enddo
       enddo
    enddo
 enddo

end subroutine admtt_field_momentum

!-----------------------------------------------------------------------
!+
!  The Hamiltonian of the state last solved
!+
!-----------------------------------------------------------------------
function admtt_energy(st) result(energy)
 type(admtt_t), intent(in) :: st
 real(dp) :: energy

 energy = st%energy

end function admtt_energy

!-----------------------------------------------------------------------
!+
!  Hamilton's equations for the solved state: dx/dt, dp/dt of the
!  particles and dh/dt, dpim/dt of the field
!+
!-----------------------------------------------------------------------
subroutine admtt_derivs(st, dxdt, dpdt, dhdt, dpimdt)
 type(admtt_t), intent(inout) :: st
 real(dp),      intent(out)   :: dxdt(3,st%nb), dpdt(3,st%nb), dhdt(:,:,:,:), dpimdt(:,:,:,:)
 real(dp) :: e, pup(3), dedg(6), dgx(3,6), lamx(4), dlamx(3,4), galpha(st%nb), fmask(3,st%nb), dedx(3)
 integer  :: a, ic

 call admtt_transpose(st, st%lam, st%mu, st%w4(:,:,:,1,2), st%w4(:,:,:,2:4,2), dpimdt, dhdt, galpha)
 ! the field enters as M h and M pim
 fmask = 0._dp
 do a = 1, st%nb
    if (.not.st%trumpet(a)) cycle
    call confine_energy(st, a, e, dedx)
    fmask(:,a) = mask_force(st, a, dpimdt, dhdt) - dedx
 enddo
 do ic = 1, 6
    dhdt(:,:,:,ic)   = st%mask*dhdt(:,:,:,ic)/wpack(ic)
    dpimdt(:,:,:,ic) = -st%mask*dpimdt(:,:,:,ic)/wpack(ic)
 enddo
 call add_confine_rates(st, dhdt, dpimdt)
 if (st%freeze_field) then
    dhdt   = 0._dp
    dpimdt = 0._dp
 else
    call per_volume(st%mesh, dhdt)
    call per_volume(st%mesh, dpimdt)
    call project(st, dhdt, power_rate)
    call project(st, dpimdt, power_rate)
 endif
 do a = 1, st%nb
    if (st%hole(a)) then
       call hole_motion(st, a, dxdt(:,a), dpdt(:,a))
       dpdt(:,a) = dpdt(:,a) + fmask(:,a)
    else
       call particle_energy(st, a, e, pup, dedg, dgx)
       call interpolate(st%mesh, st%x(:,a), 4, st%lam, lamx, dlamx, body_width(st, a), .true.)
       dxdt(:,a) = lamx(1)*pup/e - lamx(2:4)
       dpdt(:,a) = -e*dlamx(:,1) - lamx(1)*matmul(dgx, dedg) + matmul(dlamx(:,2:4), st%p(:,a))
    endif
 enddo

end subroutine admtt_derivs

!-----------------------------------------------------------------------
!+
!  Velocity dH/dp and force -dH/dx of hole a. Its position and
!  momentum enter through the singular parts of Psi and of the momentum
!  (including the trumpet momentum of a trumpet)
!  at the mesh nodes, through its own mass condition and, for the
!  position, through the fields of the holes at one another. Uses the
!  derivatives left in st by admtt_transpose.
!+
!-----------------------------------------------------------------------
subroutine hole_motion(st, a, vel, force)
 type(admtt_t), intent(in)  :: st
 integer,       intent(in)  :: a
 real(dp),      intent(out) :: vel(3), force(3)
 real(dp) :: m0, mg(3), pot, grad(3), dcdx(3), d(3), xf(3,3), rho(3), dxf(3,3,3), drho(3,3)
 real(dp) :: cmat(3,3), rvec(3), unit(3), psi, fx(0:1), c(3), dc(3,3), dcq(3)
 integer  :: b, i, j, k, l, m, n, nk
 logical  :: moving

 ! singular part of Psi: moving the hole by dx changes its field at a
 ! node by -dx.grad
 call singular_moments(st, a, .false., m0, mg)
 force = hole_coef(st, a)*mg

 ! singular part of the momentum
 n = st%mesh%n
 nk = mesh_nk(st%mesh)
 moving = any(st%p(:,a) /= 0._dp)
 vel = 0._dp
 !$omp parallel do default(shared) private(i,j,k,l,m,d,xf,rho,dxf,drho,cmat,rvec,unit,psi,fx,c,dc,dcq) &
 !$omp reduction(+:vel,force)
 do k = 1, nk
    do j = 1, n
       do i = 1, n
          d = separation(st%mesh, i, j, k, st%x(:,a))
          if (norm2(d) > cutoff*st%tab%s) cycle
          ! coefficients of X^lm and of the smooth source in W at this node
          psi  = st%pf(i,j,k)
          rvec = st%wdv(i,j,k,:)/psi**4
          do m = 1, 3
             do l = 1, 3
                cmat(l,m) = st%cps(i,j,k,ipack(l,m))/psi**4 - 4._dp*st%dpf(i,j,k,m)*st%wdv(i,j,k,l)/psi**5
             enddo
          enddo
          do m = 1, 3
             unit = 0._dp
             unit(m) = 1._dp
             call hole_momentum_field(st%tab, d, unit, .false., xf, rho, dxf, drho)
             vel(m) = vel(m) + sum(cmat*xf) + dot_product(rvec, rho)
          enddo
          if (moving) then
             call hole_momentum_field(st%tab, d, st%p(:,a), .true., xf, rho, dxf, drho)
             do l = 1, 3
                force(l) = force(l) + sum(cmat*dxf(:,:,l)) + dot_product(rvec, drho(:,l))
             enddo
          endif
          if (st%trumpet(a)) then
             call trumpet_momentum_field(st%tab, d, trumpet_kappa(st%m(a)), .true., xf, rho, dxf, drho)
             do l = 1, 3
                force(l) = force(l) + sum(cmat*dxf(:,:,l)) + dot_product(rvec, drho(:,l))
             enddo
             ! the product taken out of the Hamiltonian constraint, c.p
             if (st%remove_own_cross) then
                call own_cross_term(st%tab, d, st%m(a), hole_scale(st, a), moving, c, dc, dcq)
                vel = vel - st%lam(i,j,k,1)*c
                if (moving) force = force - st%lam(i,j,k,1)*matmul(st%p(:,a), dc)
             endif
             ! the excluded fraction moves with the hole
             if (norm2(d) < exclusion_range(st%tab%s)) then
                call exclusion_profile(st%tab%s, norm2(d), fx)
                force = force + fx(1)*d/norm2(d) &
                      *sum(wpack*st%lcps(i,j,k,:)*st%xs(i,j,k,:))/psi**4
             endif
          endif
       enddo
    enddo
 enddo
 !$omp end parallel do

 ! mass conditions
 dcdx = st%cpsi(a)*st%dureg(:,a) + st%cq(a)*matmul(st%dhreg(:,:,a), dqdh(st%pup(:,a)))
 do b = 1, st%nb
    if (b == a .or. .not.has_unknown(st, b)) cycle
    ! field of b at a in the condition of a, and of a at b in that of b
    ! (which moves against the gradient at b)
    call pair_field(st, b, st%x(:,a), .false., pot, grad)
    dcdx  = dcdx + st%cpsi(a)*grad
    call pair_field(st, a, st%x(:,b), .false., pot, grad)
    force = force + st%mu(b)*st%cpsi(b)*grad
 enddo
 force = (force - st%mu(a)*dcdx)*st%mesh%dx**3
 vel   = (vel + st%mu(a)*st%cq(a)*2._dp*st%pup(:,a))*st%mesh%dx**3

end subroutine hole_motion

end module hamiltonian_admtt
