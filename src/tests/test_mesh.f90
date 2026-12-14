!--------------------------------------------------------------------------!
! NR code — mesh unit tests
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module test_mesh
!
! Tests for mesh_base and mesh_cartesian.
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, mesh_cartesian, testutils
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, bc_periodic, bc_outgoing, mesh_get_field, mesh_set_field, &
                      mesh_periodic_index
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use testutils, only: checkval, update_test_scores
 implicit none

 public :: test_mesh_all

 private

contains

!-----------------------------------------------------------------------
!+
!  Run all mesh unit tests
!+
!-----------------------------------------------------------------------
subroutine test_mesh_all(ntests, npass)
 integer, intent(inout) :: ntests, npass

 call test_mesh_coords(ntests, npass)
 call test_mesh_periodic_ghosts(ntests, npass)
 call test_mesh_allocate_copy(ntests, npass)
 call test_mesh_polymorphism(ntests, npass)

end subroutine test_mesh_all

!-----------------------------------------------------------------------
!+
!  Cell-centre coordinates match x0 + (i-1)*dx
!+
!-----------------------------------------------------------------------
subroutine test_mesh_coords(ntests, npass)
 type(cartesian_mesh) :: m
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: x, y, z

 write(*,'(/,a)') '--> testing mesh coordinates'
 call mesh_cartesian_init(m, nx=5, ny=4, nz=3, nghost=1, nvar=1, &
      dx=0.1_dp, dy=0.2_dp, dz=0.3_dp, x0=-1._dp, y0=2._dp, z0=0._dp)
 call m%coord(3, 2, 2, x, y, z)
 call checkval(x, -0.8_dp, 1.d-14, nfail(1), 'coord x')
 call update_test_scores(ntests, nfail, npass)
 call checkval(y, 2.2_dp, 1.d-14, nfail(1), 'coord y')
 call update_test_scores(ntests, nfail, npass)
 call checkval(z, 0.3_dp, 1.d-14, nfail(1), 'coord z')
 call update_test_scores(ntests, nfail, npass)

end subroutine test_mesh_coords

!-----------------------------------------------------------------------
!+
!  Periodic ghost fill for nghost = 1, 2, 3
!+
!-----------------------------------------------------------------------
subroutine test_mesh_periodic_ghosts(ntests, npass)
 integer, intent(inout) :: ntests, npass
 integer :: ng

 write(*,'(/,a)') '--> testing periodic ghost fill'
 do ng = 1, 3
    call test_periodic_ghost_one(ng, ntests, npass)
 enddo

end subroutine test_mesh_periodic_ghosts

!-----------------------------------------------------------------------
!+
!  Periodic ghost fill at a single ghost width
!+
!-----------------------------------------------------------------------
subroutine test_periodic_ghost_one(nghost, ntests, npass)
 integer, intent(in) :: nghost
 integer, intent(inout) :: ntests, npass
 type(cartesian_mesh) :: m
 integer :: nfail(1), i, j, k, iv
 real(dp) :: val, ref
 character(len=32) :: label

 call mesh_cartesian_init(m, nx=6, ny=5, nz=4, nghost=nghost, nvar=2, &
      dx=1._dp, dy=1._dp, dz=1._dp, x0=0._dp, y0=0._dp, z0=0._dp)
 call m%allocate_fields()

 do iv = 1, m%nvar
    do k = 1, m%nz
       do j = 1, m%ny
          do i = 1, m%nx
             call mesh_set_field(m, i, j, k, iv, real(100*iv + 10*i + j + 0.1_dp*k, kind=dp))
          enddo
       enddo
    enddo
 enddo

 call m%fill_ghosts()

 ! left x ghost
 i = 1 - nghost
 call mesh_get_field(m, i, 2, 2, 1, val)
 ref = real(100 + 10*mesh_periodic_index(i, m%nx) + 2 + 0.2_dp, kind=dp)
 write(label,'(a,i0)') 'periodic ghost ng=', nghost
 call checkval(val, ref, 1.d-12, nfail(1), trim(label)//' left x')
 call update_test_scores(ntests, nfail, npass)

 ! right x ghost
 i = m%nx + nghost
 call mesh_get_field(m, i, 2, 2, 1, val)
 ref = real(100 + 10*mesh_periodic_index(i, m%nx) + 2 + 0.2_dp, kind=dp)
 call checkval(val, ref, 1.d-12, nfail(1), trim(label)//' right x')
 call update_test_scores(ntests, nfail, npass)

 ! corner ghost (all directions periodic)
 call mesh_get_field(m, 1 - nghost, 1 - nghost, 1 - nghost, 2, val)
 i = mesh_periodic_index(1 - nghost, m%nx)
 j = mesh_periodic_index(1 - nghost, m%ny)
 k = mesh_periodic_index(1 - nghost, m%nz)
 ref = real(200 + 10*i + j + 0.1_dp*k, kind=dp)
 call checkval(val, ref, 1.d-12, nfail(1), trim(label)//' corner')
 call update_test_scores(ntests, nfail, npass)

 call mesh_cartesian_destroy(m)

end subroutine test_periodic_ghost_one

!-----------------------------------------------------------------------
!+
!  Allocate, set, copy between meshes
!+
!-----------------------------------------------------------------------
subroutine test_mesh_allocate_copy(ntests, npass)
 type(cartesian_mesh) :: m1, m2
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: v1, v2

 write(*,'(/,a)') '--> testing mesh allocate and copy'
 call mesh_cartesian_init(m1, nx=4, ny=4, nz=4, nghost=2, nvar=1, &
      dx=0.5_dp, dy=0.5_dp, dz=0.5_dp, x0=0._dp, y0=0._dp, z0=0._dp)
 call m1%allocate_fields()
 call mesh_set_field(m1, 2, 2, 2, 1, 7._dp)
 call mesh_cartesian_init(m2, nx=4, ny=4, nz=4, nghost=2, nvar=1, &
      dx=0.5_dp, dy=0.5_dp, dz=0.5_dp, x0=0._dp, y0=0._dp, z0=0._dp)
 call m2%allocate_fields()
 call m2%copy_fields(m1)
 call mesh_get_field(m2, 2, 2, 2, 1, v2)
 call checkval(v2, 7._dp, 1.d-14, nfail(1), 'copy_fields value')
 call update_test_scores(ntests, nfail, npass)

 ! deallocate and confirm size after re-allocate
 call m1%deallocate_fields()
 if (allocated(m1%u)) then
    nfail(1) = 1
 else
    nfail(1) = 0
 endif
 call update_test_scores(ntests, nfail, npass)
 call m1%allocate_fields()
 call mesh_set_field(m1, 0, 1, 1, 1, 3._dp)
 call mesh_get_field(m1, 0, 1, 1, 1, v1)
 call checkval(v1, 3._dp, 1.d-14, nfail(1), 'ghost index storage')
 call update_test_scores(ntests, nfail, npass)

 call mesh_cartesian_destroy(m1)
 call mesh_cartesian_destroy(m2)

end subroutine test_mesh_allocate_copy

!-----------------------------------------------------------------------
!+
!  Polymorphic use via class(mesh_base)
!+
!-----------------------------------------------------------------------
subroutine test_mesh_polymorphism(ntests, npass)
 class(mesh_type), allocatable :: mp
 type(cartesian_mesh), allocatable :: mc
 integer, intent(inout) :: ntests, npass
 integer :: nfail(1)
 real(dp) :: x, y, z, val

 write(*,'(/,a)') '--> testing mesh polymorphism (class(mesh_type))'
 allocate(cartesian_mesh::mp)
 select type (m => mp)
 type is (cartesian_mesh)
    call mesh_cartesian_init(m, nx=3, ny=3, nz=3, nghost=1, nvar=1, &
         dx=2._dp, dy=2._dp, dz=2._dp, x0=1._dp, y0=1._dp, z0=1._dp, &
         bc_x=bc_outgoing, bc_y=bc_periodic, bc_z=bc_periodic)
    call m%allocate_fields()
    call mesh_set_field(m, 1, 1, 1, 1, 42._dp)
    call m%fill_ghosts()
    call mesh_get_field(m, 0, 1, 1, 1, val)
    call checkval(val, 42._dp, 1.d-14, nfail(1), 'outgoing x ghost copies edge')
    call update_test_scores(ntests, nfail, npass)
 end select
 call mp%coord(2, 2, 2, x, y, z)
 call checkval(x, 3._dp, 1.d-14, nfail(1), 'polymorphic coord')
 call update_test_scores(ntests, nfail, npass)

 allocate(mc)
 call mesh_cartesian_init(mc, nx=3, ny=3, nz=3, nghost=1, nvar=1, &
      dx=2._dp, dy=2._dp, dz=2._dp, x0=1._dp, y0=1._dp, z0=1._dp)
 call mc%copy_fields(mp)
 call mesh_get_field(mc, 1, 1, 1, 1, val)
 call checkval(val, 42._dp, 1.d-14, nfail(1), 'polymorphic copy_fields')
 call update_test_scores(ntests, nfail, npass)

 call mesh_cartesian_destroy(mc)
 deallocate(mp)

end subroutine test_mesh_polymorphism

end module test_mesh
