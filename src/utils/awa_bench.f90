!--------------------------------------------------------------------------!
! NR code — AwA benchmark driver
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
program awa_bench
 use kinds, only: dp
 use mesh_cartesian, only: cartesian_mesh, mesh_cartesian_init, mesh_cartesian_destroy
 use nr_evolve, only: set_formulation, evolve_nvars, evolve_rhs, evolve_constraints
 use awa_initial_data
 use awa_analytic, only: awa_gowdy_t0, awa_two_pi
 use integrators, only: rk4_step_mesh, cfl_timestep_3d
 use nr_options, only: courant, fd_order, eps_diss, kappa1, kappa2, bssn_eta, lapse_gauge, prescribed_lapse
 use conformal_layout, only: ivar_chi, ivar_Gamx, ivar_Gamy, ivar_Gamz
 use mesh_base, only: mesh_type, mesh_interior_limits
 integer :: ierr, nx, step, iform, i, j, k, imin, imax, jmin, jmax, kmin, kmax
 character(len=8) :: forms(4) = ['bssn    ','z4c     ','ccz4    ','ghg     ']
 type(cartesian_mesh) :: mesh
 real(dp), allocatable :: u(:,:,:,:), un(:,:,:,:)
 real(dp) :: t, dt, tf, err, cnorm, x, y, z, gam_err, h_ana, gzz_ana, gzz_num
 fd_order=4; kappa1=0.02_dp; kappa2=0._dp; bssn_eta=0._dp; nx=32

 write(*,'(a)') '=== AwA reference comparison (nx=32) ==='
 write(*,'(a)') 'Published linear wave: L=1, N=50rho, A=1e-8, harmonic gauge, T=1000 crossings'
 write(*,'(a)') 'Our box: [0,2pi), k=1, 1 crossing = t=2pi'
 write(*,'(a)') ''

 ! IC checks
 call set_formulation('bssn', ierr=ierr)
 call mesh_cartesian_init(mesh, nx=nx, ny=nx, nz=nx, nghost=3, nvar=evolve_nvars(), &
      dx=awa_two_pi/nx, dy=awa_two_pi/nx, dz=awa_two_pi/nx, x0=0._dp, y0=0._dp, z0=0._dp)
 call mesh%allocate_fields(); allocate(u, mold=mesh%u)
 call awa_init_linear_wave(mesh, u, 'bssn', t=0._dp, amplitude=1.d-8)
 call awa_prepare_mesh(mesh, u, 'bssn')
 call evolve_constraints(mesh, 0._dp, u, cnorm)
 write(*,'(a,1p,e12.4)') 'BSSN linear wave IC constraint L2 = ', cnorm
 call awa_init_gowdy_expanding(mesh, u, 'bssn', t=awa_gowdy_t0)
 call awa_prepare_mesh(mesh, u, 'bssn')
 call evolve_constraints(mesh, awa_gowdy_t0, u, cnorm)
 write(*,'(a,1p,e12.4)') 'BSSN Gowdy IC constraint L2 = ', cnorm
 call mesh_cartesian_destroy(mesh); deallocate(u)

 write(*,'(a)') ''
 write(*,'(a)') '--- Linear wave g_zz L2 error vs time ---'
 write(*,'(a)') 'form    gauge          t       err_gzz      cnorm'
 eps_diss=0._dp
 do iform=1,4
    if (trim(forms(iform))=='ghg    ') then
       lapse_gauge='1pluslog'; prescribed_lapse='none'
    else
       lapse_gauge='frozen'; prescribed_lapse='none'
    endif
    call set_formulation(trim(forms(iform)), ierr=ierr)
    call mesh_cartesian_init(mesh, nx=nx, ny=nx, nz=nx, nghost=3, nvar=evolve_nvars(), &
         dx=awa_two_pi/nx, dy=awa_two_pi/nx, dz=awa_two_pi/nx, x0=0._dp, y0=0._dp, z0=0._dp)
    call mesh%allocate_fields(); allocate(u, mold=mesh%u); allocate(un, mold=u)
    call awa_init_linear_wave(mesh, u, trim(forms(iform)), t=0._dp, amplitude=1.d-8)
    call awa_prepare_mesh(mesh, u, trim(forms(iform)))
    t=0._dp; dt=cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    tf=awa_two_pi
    do step=1,5000000
       if (t>=tf) exit
       if (t+dt>tf) dt=tf-t
       call rk4_step_mesh(mesh, t, dt, u, rhs, un); u=un; mesh%u=u; t=t+dt
       if (abs(t-1._dp)<1.d-6 .or. abs(t-2._dp)<1.d-6 .or. abs(t-awa_two_pi)<1.d-6) then
          err=awa_linear_wave_gzz_l2_error(mesh,u,trim(forms(iform)),t,1.d-8)
          call evolve_constraints(mesh,t,u,cnorm)
          write(*,'(a,1x,a,1p,e10.3,1p,e12.4,1p,e12.4)') trim(forms(iform)),' frozen',t,err,cnorm
       endif
    enddo
    call mesh_cartesian_destroy(mesh); deallocate(u,un)
 enddo

 write(*,'(a)') ''
 write(*,'(a)') '--- Gowdy g_xx L2 error vs time (prescribed lapse BSSN-like) ---'
 write(*,'(a)') 'Published: expanding to t~13+ with dissipation (rho=4); crash without'
 eps_diss=0.05_dp
 do iform=1,4
    if (trim(forms(iform))=='ghg    ') then
       lapse_gauge='1pluslog'; prescribed_lapse='none'
    else
       lapse_gauge='prescribed'; prescribed_lapse='gowdy'
    endif
    call set_formulation(trim(forms(iform)), ierr=ierr)
    call mesh_cartesian_init(mesh, nx=nx, ny=nx, nz=nx, nghost=3, nvar=evolve_nvars(), &
         dx=awa_two_pi/nx, dy=awa_two_pi/nx, dz=awa_two_pi/nx, x0=0._dp, y0=0._dp, z0=0._dp)
    call mesh%allocate_fields(); allocate(u, mold=mesh%u); allocate(un, mold=u)
    call awa_init_gowdy_expanding(mesh, u, trim(forms(iform)), t=awa_gowdy_t0)
    call awa_prepare_mesh(mesh, u, trim(forms(iform)))
    t=awa_gowdy_t0; dt=cfl_timestep_3d(1._dp, mesh%dx, mesh%dy, mesh%dz, courant)
    tf=awa_gowdy_t0+awa_two_pi/4._dp
    do step=1,5000000
       if (t>=tf) exit
       if (t+dt>tf) dt=tf-t
       call rk4_step_mesh(mesh, t, dt, u, rhs, un); u=un; mesh%u=u; t=t+dt
       if (abs(t-(awa_gowdy_t0+0.1_dp))<1.d-4 .or. abs(t-(awa_gowdy_t0+1._dp))<1.d-4 .or. &
            abs(t-(awa_gowdy_t0+2._dp))<1.d-4) then
          err=awa_gowdy_gxx_l2_error(mesh,u,trim(forms(iform)),t)
          call evolve_constraints(mesh,t,u,cnorm)
          write(*,'(a,1x,1p,e10.3,1p,e12.4,1p,e12.4)') trim(forms(iform)),t,err,cnorm
       endif
       if (maxval(abs(u)) /= maxval(abs(u))) then
          write(*,'(a,a,1p,e10.3)') trim(forms(iform)),' NaN at t=',t; exit
       endif
    enddo
    if (t>=tf-1.d-6) then
       err=awa_gowdy_gxx_l2_error(mesh,u,trim(forms(iform)),tf)
       write(*,'(a,a,1p,e10.3,1p,e12.4)') trim(forms(iform)),' final t=',tf,' err=',err
    endif
    call mesh_cartesian_destroy(mesh); deallocate(u,un)
 enddo
contains
 subroutine rhs(mesh,t,u,dudt)
  class(mesh_type), intent(inout) :: mesh
  real(dp), intent(in) :: t
  real(dp), intent(in) :: u(:,:,:,:)
  real(dp), intent(out) :: dudt(:,:,:,:)
  call evolve_rhs(mesh,t,u,dudt)
 end subroutine rhs
end program
