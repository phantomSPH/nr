!--------------------------------------------------------------------------!
! NR code — the transverse-traceless field on a periodic mesh
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module tt_field
!
! Free dynamics of the transverse-traceless metric perturbation h_ij and
! its conjugate momentum pi_ij (units G = c = 1), with Hamiltonian
!
!   H_f = sum_cells dV [ 16 pi (pi_ij)^2 - h_ij (Lap h)_ij / (64 pi) ]
!
! so that dh/dt = 32 pi pi_ij and d(pi)/dt = Lap(h)/(32 pi) + S_ij/2 for
! a transverse-traceless source S_ij, i.e. box(h) = -16 pi S.
!
! :References: notes D5 (nrsph repository, docs/d5_linear_field.tex)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_fd, tt_projection
!
 use kinds,         only: dp
 use mesh_fd,       only: mesh_t, mesh_laplacian_tensor
 use tt_projection, only: tensor_dot, poisson_periodic
 implicit none

 real(dp), parameter :: pi_ = 3.1415926535897932384626433832795_dp

 public :: tt_field_energy, tt_field_kick, tt_field_drift, tt_field_static

 private

contains

!-----------------------------------------------------------------------
!+
!  Energy of the free field
!+
!-----------------------------------------------------------------------
function tt_field_energy(mesh, h, pim) result(energy)
 type(mesh_t), intent(in) :: mesh
 real(dp),     intent(in) :: h(:,:,:,:), pim(:,:,:,:)
 real(dp) :: energy
 real(dp), allocatable :: lap(:,:,:,:)

 allocate(lap, mold=h)
 call mesh_laplacian_tensor(mesh, h, lap)
 energy = mesh%dx**3*(16._dp*pi_*tensor_dot(pim, pim) - tensor_dot(h, lap)/(64._dp*pi_))
 deallocate(lap)

end function tt_field_energy

!-----------------------------------------------------------------------
!+
!  Advance the momentum by dt at fixed h, with transverse-traceless
!  source src
!+
!-----------------------------------------------------------------------
subroutine tt_field_kick(mesh, h, src, dt, pim)
 type(mesh_t), intent(in)    :: mesh
 real(dp),     intent(in)    :: h(:,:,:,:), src(:,:,:,:), dt
 real(dp),     intent(inout) :: pim(:,:,:,:)
 real(dp), allocatable :: lap(:,:,:,:)

 allocate(lap, mold=h)
 call mesh_laplacian_tensor(mesh, h, lap)
 pim = pim + dt*(lap/(32._dp*pi_) + 0.5_dp*src)
 deallocate(lap)

end subroutine tt_field_kick

!-----------------------------------------------------------------------
!+
!  Advance the field by dt at fixed momentum
!+
!-----------------------------------------------------------------------
subroutine tt_field_drift(pim, dt, h)
 real(dp), intent(in)    :: pim(:,:,:,:), dt
 real(dp), intent(inout) :: h(:,:,:,:)

 h = h + dt*32._dp*pi_*pim

end subroutine tt_field_drift

!-----------------------------------------------------------------------
!+
!  Field in equilibrium with a static transverse-traceless source:
!  Lap(h) = -16 pi src
!+
!-----------------------------------------------------------------------
subroutine tt_field_static(mesh, src, h)
 type(mesh_t), intent(in)  :: mesh
 real(dp),     intent(in)  :: src(:,:,:,:)
 real(dp),     intent(out) :: h(:,:,:,:)
 integer :: ic

 do ic = 1, 6
    call poisson_periodic(mesh, -16._dp*pi_*src(:,:,:,ic), h(:,:,:,ic))
 enddo

end subroutine tt_field_static

end module tt_field
