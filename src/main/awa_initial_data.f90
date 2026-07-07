!--------------------------------------------------------------------------!
! NR code — Apples-with-Apples shared initial data
!--------------------------------------------------------------------------!
module awa_initial_data
!
! Travelling gauge-wave and Minkowski initial data shared across evolution
! formulations for Apples-with-Apples comparison tests.
!
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, mesh_base, evolve_bssn, evolve_z4c, evolve_ccz4, evolve_ghg,
!                 bssn_layout, z4c_layout
!
 use kinds, only: dp
 use mesh_base, only: mesh_type, mesh_interior_limits
 use evolve_bssn, only: evolve_bssn_init_minkowski
 use evolve_z4c, only: evolve_z4c_init_minkowski
 use evolve_ccz4, only: evolve_ccz4_init_minkowski
 use evolve_ghg, only: evolve_ghg_init_minkowski, evolve_ghg_init_gauge_wave, evolve_ghg_sync_auxiliary
 use bssn_layout, only: ivar_chi, ivar_gxx, ivar_gyy, ivar_gzz, ivar_K, &
      ivar_Axx, ivar_Ayy, ivar_Azz, ivar_Gamx, ivar_Gamy, ivar_Gamz, ivar_alpha, &
      ivar_betax, ivar_betay, ivar_betaz
 use z4c_layout, only: ivar_theta, ivar_Zx, ivar_Zy, ivar_Zz
 use ghg_layout, only: ivar_gxx_ghg => ivar_gxx, ivar_betax_ghg => ivar_betax

 public :: awa_nformulations
 public :: awa_formulation_name
 public :: awa_init_minkowski
 public :: awa_init_gauge_wave
 public :: awa_init_shifted_gauge_wave
 public :: awa_gauge_wave_gxx
 public :: awa_physical_gxx
 public :: awa_gauge_wave_l2_error
 public :: awa_formulation_is_ghg
 public :: awa_prepare_mesh

 private

 integer, parameter :: awa_nformulations = 4

contains

!----------------------------------------------------------------
!+
!  Name of formulation iform in [0, awa_nformulations-1]
!+
!----------------------------------------------------------------
subroutine awa_formulation_name(iform, name)
 integer, intent(in) :: iform
 character(len=*), intent(out) :: name

 select case (iform)
 case (0)
    name = 'bssn'
 case (1)
    name = 'z4c'
 case (2)
    name = 'ccz4'
 case (3)
    name = 'ghg'
 case default
    name = 'unknown'
 end select

end subroutine awa_formulation_name

!----------------------------------------------------------------
!+
!  Minkowski initial data for the named formulation
!+
!----------------------------------------------------------------
subroutine awa_init_minkowski(mesh, u, formulation)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 character(len=*), intent(in) :: formulation
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('bssn')
    call evolve_bssn_init_minkowski(mesh, u)
 case ('z4c')
    call evolve_z4c_init_minkowski(mesh, u)
 case ('ccz4')
    call evolve_ccz4_init_minkowski(mesh, u)
 case ('ghg')
    call evolve_ghg_init_minkowski(mesh, u)
 case default
    write(*,'(a,a,a)') ' ERROR: awa_init_minkowski unknown formulation "', trim(key), '"'
    stop 1
 end select

end subroutine awa_init_minkowski

!----------------------------------------------------------------
!+
!  Travelling x-gauge-wave IC: g_xx = 1 + A sin(k(x-t)), flat in y,z
!+
!----------------------------------------------------------------
subroutine awa_init_gauge_wave(mesh, u, formulation, t, amplitude, kx)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 character(len=*), intent(in) :: formulation
 real(dp), intent(in) :: t, amplitude, kx
 character(len=32) :: key

 key = trim(adjustl(formulation))
 select case (key)
 case ('ghg')
    call evolve_ghg_init_gauge_wave(mesh, u, t, amplitude, kx)
 case ('bssn', 'z4c', 'ccz4')
    call awa_gauge_wave_bssn_like(mesh, u, t, amplitude, kx, trim(key) == 'z4c' .or. trim(key) == 'ccz4')
 case default
    write(*,'(a,a,a)') ' ERROR: awa_init_gauge_wave unknown formulation "', trim(key), '"'
    stop 1
 end select

end subroutine awa_init_gauge_wave

!----------------------------------------------------------------
!+
!  Shifted gauge wave: same metric as gauge wave plus uniform beta^x
!+
!----------------------------------------------------------------
subroutine awa_init_shifted_gauge_wave(mesh, u, formulation, t, amplitude, kx, beta_x)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 character(len=*), intent(in) :: formulation
 real(dp), intent(in) :: t, amplitude, kx, beta_x
 character(len=32) :: key
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, ibetax

 call awa_init_gauge_wave(mesh, u, formulation, t, amplitude, kx)
 key = trim(adjustl(formulation))
 ! GHG stores beta^x at ivar_betax=14; BSSN/Z4c/CCZ4 use ivar_betax=19 (GHG index 19 is rho^y)
 if (key == 'ghg') then
    ibetax = ivar_betax_ghg
 else
    ibetax = ivar_betax
 endif
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          u(i, j, k, ibetax) = beta_x
       enddo
    enddo
 enddo

end subroutine awa_init_shifted_gauge_wave

!----------------------------------------------------------------
!+
!  Analytic physical g_xx for the travelling gauge wave
!+
!----------------------------------------------------------------
real(dp) function awa_gauge_wave_gxx(x, t, amplitude, kx)
 real(dp), intent(in) :: x, t, amplitude, kx

 awa_gauge_wave_gxx = 1._dp + amplitude * sin(kx * (x - t))

end function awa_gauge_wave_gxx

!----------------------------------------------------------------
!+
!  Physical g_xx extracted from the active evolution state
!+
!----------------------------------------------------------------
real(dp) function awa_physical_gxx(u, ivar_gxx_idx, ivar_chi_idx)
 real(dp), intent(in) :: u(:)
 integer, intent(in) :: ivar_gxx_idx, ivar_chi_idx

 if (ivar_chi_idx > 0) then
    awa_physical_gxx = u(ivar_gxx_idx) / u(ivar_chi_idx)
 else
    awa_physical_gxx = u(ivar_gxx_idx)
 endif

end function awa_physical_gxx

!----------------------------------------------------------------
!+
!  L2 error of physical g_xx against the analytic gauge wave
!+
!----------------------------------------------------------------
real(dp) function awa_gauge_wave_l2_error(mesh, u, formulation, t, amplitude, kx, ghg_metric)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(in) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 character(len=*), intent(in) :: formulation
 real(dp), intent(in) :: t, amplitude, kx
 logical, intent(in), optional :: ghg_metric
 real(dp) :: x, y, z, gxx, gxx_a, sumsq
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, n
 logical :: use_ghg

 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)
 use_ghg = .false.
 if (present(ghg_metric)) use_ghg = ghg_metric
 sumsq = 0._dp
 n = 0
 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          gxx_a = awa_gauge_wave_gxx(x, t, amplitude, kx)
          if (use_ghg) then
             gxx = u(i, j, k, ivar_gxx_ghg)
          else
             gxx = awa_physical_gxx(u(i, j, k, :), ivar_gxx, ivar_chi)
          endif
          sumsq = sumsq + (gxx - gxx_a)**2
          n = n + 1
       enddo
    enddo
 enddo
 if (n > 0) then
    awa_gauge_wave_l2_error = sqrt(sumsq / real(n, dp))
 else
    awa_gauge_wave_l2_error = 0._dp
 endif

end function awa_gauge_wave_l2_error

!----------------------------------------------------------------
!+
!  True when formulation is GHG (avoids padded-string compare pitfalls)
!+
!----------------------------------------------------------------
logical function awa_formulation_is_ghg(formulation)
 character(len=*), intent(in) :: formulation

 awa_formulation_is_ghg = (len_trim(formulation) == 3 .and. formulation(1:3) == 'ghg')

end function awa_formulation_is_ghg

!----------------------------------------------------------------
!+
!  Fill periodic ghosts and sync GHG auxiliary fields if needed
!+
!----------------------------------------------------------------
subroutine awa_prepare_mesh(mesh, u, formulation)
 class(mesh_type), intent(inout) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 character(len=*), intent(in) :: formulation
 character(len=32) :: key

 mesh%u = u
 call mesh%fill_ghosts()
 u = mesh%u
 key = trim(adjustl(formulation))
 if (key == 'ghg') call evolve_ghg_sync_auxiliary(mesh, u)

end subroutine awa_prepare_mesh

!----------------------------------------------------------------
!+
!  BSSN-like gauge-wave IC (used for bssn, z4c, ccz4)
!+
!----------------------------------------------------------------
subroutine awa_gauge_wave_bssn_like(mesh, u, t, amplitude, kx, with_z4c_fields)
 class(mesh_type), intent(in) :: mesh
 real(dp), intent(inout) :: u(1-mesh%nghost:, 1-mesh%nghost:, 1-mesh%nghost:, :)
 real(dp), intent(in) :: t, amplitude, kx
 logical, intent(in) :: with_z4c_fields
 real(dp) :: x, y, z, h, dhdx, gxx, detg, chi, ktrace, kxx
 real(dp) :: gtilde_xx, gtilde_yy, gtilde_zz, axx, ayy, azz
 real(dp) :: dchidx, gamx
 integer :: i, j, k, imin, imax, jmin, jmax, kmin, kmax

 call evolve_bssn_init_minkowski(mesh, u)
 call mesh_interior_limits(mesh, imin, imax, jmin, jmax, kmin, kmax)

 do k = kmin, kmax
    do j = jmin, jmax
       do i = imin, imax
          call mesh%coord(i, j, k, x, y, z)
          h = amplitude * sin(kx * (x - t))
          dhdx = amplitude * kx * cos(kx * (x - t))
          gxx = 1._dp + h
          detg = gxx
          chi = detg**(-1._dp/3._dp)
          gtilde_xx = chi * gxx
          gtilde_yy = chi
          gtilde_zz = chi
          kxx = 0.5_dp * amplitude * kx * cos(kx * (x - t))
          ktrace = kxx / gxx
          axx = chi * (kxx - ktrace * gxx / 3._dp)
          ayy = chi * (-ktrace / 3._dp)
          azz = chi * (-ktrace / 3._dp)
          dchidx = -chi * dhdx / (3._dp * gxx)
          gamx = -dchidx / chi

          u(i, j, k, ivar_chi) = chi
          u(i, j, k, ivar_gxx) = gtilde_xx
          u(i, j, k, ivar_gyy) = gtilde_yy
          u(i, j, k, ivar_gzz) = gtilde_zz
          u(i, j, k, ivar_K) = ktrace
          u(i, j, k, ivar_Axx) = axx
          u(i, j, k, ivar_Ayy) = ayy
          u(i, j, k, ivar_Azz) = azz
          u(i, j, k, ivar_Gamx) = gamx
          u(i, j, k, ivar_Gamy) = 0._dp
          u(i, j, k, ivar_Gamz) = 0._dp
          u(i, j, k, ivar_alpha) = 1._dp
          if (with_z4c_fields) then
             u(i, j, k, ivar_theta) = 0._dp
             u(i, j, k, ivar_Zx) = 0._dp
             u(i, j, k, ivar_Zy) = 0._dp
             u(i, j, k, ivar_Zz) = 0._dp
          endif
       enddo
    enddo
 enddo

end subroutine awa_gauge_wave_bssn_like

end module awa_initial_data
