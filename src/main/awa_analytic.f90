!--------------------------------------------------------------------------!
! NR code — Apples-with-Apples analytic solutions
!--------------------------------------------------------------------------!
module awa_analytic
!
! Closed-form AwA linear-wave and polarised-Gowdy quantities used for
! initial data and error norms (Alcubierre et al. 2004; Babiuc et al. 2008).
!
! Spatial coordinates follow the AwA specification: periodic cell-centred
! grids on [-0.5, 0.5) with length L = 1 and wavenumber k = 2*pi (one
! wavelength per unit interval; Babiuc et al. appendix A.2 / A.5).
!
! :References: Alcubierre et al., Class. Quantum Grav. 21, 589 (2004);
!              Babiuc et al., Class. Quantum Grav. 25, 125012 (2008)
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 public :: awa_two_pi
 public :: awa_domain_length
 public :: awa_domain_min
 public :: awa_k
 public :: awa_crossing_time
 public :: awa_mesh_origin
 public :: awa_gowdy_t0
 public :: awa_bessel_j0
 public :: awa_bessel_j1
 public :: awa_linear_wave_h
 public :: awa_linear_wave_dhdt
 public :: awa_linear_wave_dhdx
 public :: awa_linear_wave_gyy
 public :: awa_linear_wave_gzz
 public :: awa_linear_wave_kyy
 public :: awa_linear_wave_kzz
 public :: awa_gowdy_p
 public :: awa_gowdy_pt
 public :: awa_gowdy_pz
 public :: awa_gowdy_lambda
 public :: awa_gowdy_lambdat
 public :: awa_gowdy_lambdaz
 public :: awa_gowdy_gxx
 public :: awa_gowdy_gyy
 public :: awa_gowdy_gzz
 public :: awa_gowdy_alpha
 public :: awa_gowdy_dalpha_dt
 public :: awa_gowdy_kxx
 public :: awa_gowdy_kyy
 public :: awa_gowdy_kzz
 public :: awa_gowdy_ktrace
 public :: awa_bssn_gam_from_diagonal_x
 public :: awa_bssn_gam_from_diagonal_z
 public :: awa_gowdy_bssn_gam
 public :: awa_gowdy_bssn_gam_dt

 private

 real(dp), parameter :: awa_two_pi = 6.283185307179586_dp
 real(dp), parameter :: awa_domain_length = 1._dp
 real(dp), parameter :: awa_domain_min = -0.5_dp
 real(dp), parameter :: awa_k = awa_two_pi
 ! One wavelength crossing time for unit-speed AwA linear / gauge waves.
 real(dp), parameter :: awa_crossing_time = awa_domain_length
 real(dp), parameter :: awa_gowdy_t0 = 1._dp

contains

!----------------------------------------------------------------
!+
!  Left edge of the periodic AwA cell-centred grid for spacing dx
!+
!----------------------------------------------------------------
real(dp) function awa_mesh_origin(dx)
 real(dp), intent(in) :: dx

 awa_mesh_origin = awa_domain_min + 0.5_dp * dx

end function awa_mesh_origin

!----------------------------------------------------------------
!+
!  Bessel J0(x) via series for moderate |x| and asymptotic form
!+
!----------------------------------------------------------------
real(dp) function awa_bessel_j0(x)
 real(dp), intent(in) :: x
 real(dp) :: ax, xhalf, term, sumval
 integer :: m

 ax = abs(x)
 if (ax > 30._dp) then
    awa_bessel_j0 = sqrt(2._dp / (awa_two_pi * ax)) * cos(ax - 0.7853981633974483_dp)
    if (x < 0._dp) awa_bessel_j0 = awa_bessel_j0
 else
    xhalf = 0.5_dp * x
    sumval = 1._dp
    term = 1._dp
    do m = 1, 40
       term = -term * (xhalf / real(m, dp))**2
       sumval = sumval + term
       if (abs(term) < 1.d-16 * abs(sumval)) exit
    enddo
    awa_bessel_j0 = sumval
 endif

end function awa_bessel_j0

!----------------------------------------------------------------
!+
!  Bessel J1(x) via series for moderate |x| and asymptotic form
!+
!----------------------------------------------------------------
real(dp) function awa_bessel_j1(x)
 real(dp), intent(in) :: x
 real(dp) :: ax, xhalf, term, sumval
 integer :: m

 ax = abs(x)
 if (ax > 30._dp) then
    awa_bessel_j1 = sqrt(2._dp / (awa_two_pi * ax)) * cos(ax - 2.356194490192345_dp)
    if (x < 0._dp) awa_bessel_j1 = -awa_bessel_j1
 else
    xhalf = 0.5_dp * x
    sumval = xhalf
    term = xhalf
    do m = 1, 40
       term = -term * (xhalf / real(m + 1, dp)) * (xhalf / real(m, dp))
       sumval = sumval + term
       if (abs(term) < 1.d-16 * abs(sumval)) exit
    enddo
    awa_bessel_j1 = sumval
 endif

end function awa_bessel_j1

!----------------------------------------------------------------
!+
!  AwA linear wave H = A sin(k (x - t)) with k = 2 pi on [-0.5, 0.5)
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_h(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_h = amplitude * sin(awa_k * (x - t))

end function awa_linear_wave_h

!----------------------------------------------------------------
!+
!  Time derivative of H for the linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_dhdt(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_dhdt = -amplitude * awa_k * cos(awa_k * (x - t))

end function awa_linear_wave_dhdt

!----------------------------------------------------------------
!+
!  Spatial derivative of H for the linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_dhdx(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_dhdx = amplitude * awa_k * cos(awa_k * (x - t))

end function awa_linear_wave_dhdx

!----------------------------------------------------------------
!+
!  Physical g_yy = 1 + H for the AwA linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_gyy(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_gyy = 1._dp + awa_linear_wave_h(x, t, amplitude)

end function awa_linear_wave_gyy

!----------------------------------------------------------------
!+
!  Physical g_zz = 1 - H for the AwA linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_gzz(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_gzz = 1._dp - awa_linear_wave_h(x, t, amplitude)

end function awa_linear_wave_gzz

!----------------------------------------------------------------
!+
!  Physical K_yy = -0.5 d_t H for the AwA linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_kyy(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_kyy = -0.5_dp * awa_linear_wave_dhdt(x, t, amplitude)

end function awa_linear_wave_kyy

!----------------------------------------------------------------
!+
!  Physical K_zz = +0.5 d_t H for the AwA linear wave
!+
!----------------------------------------------------------------
real(dp) function awa_linear_wave_kzz(x, t, amplitude)
 real(dp), intent(in) :: x, t, amplitude

 awa_linear_wave_kzz = 0.5_dp * awa_linear_wave_dhdt(x, t, amplitude)

end function awa_linear_wave_kzz

!----------------------------------------------------------------
!+
!  Polarised Gowdy P(t,z) = J0(2 pi t) cos(2 pi z) on [-0.5, 0.5)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_p(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: arg

 arg = awa_two_pi * t
 awa_gowdy_p = awa_bessel_j0(arg) * cos(awa_k * z)

end function awa_gowdy_p

!----------------------------------------------------------------
!+
!  Time derivative of P for the polarised Gowdy solution
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_pt(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: arg

 arg = awa_two_pi * t
 awa_gowdy_pt = -awa_two_pi * awa_bessel_j1(arg) * cos(awa_k * z)

end function awa_gowdy_pt

!----------------------------------------------------------------
!+
!  Spatial derivative of P for the polarised Gowdy solution
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_pz(t, z)
 real(dp), intent(in) :: t, z

 awa_gowdy_pz = -awa_k * awa_bessel_j0(awa_two_pi * t) * sin(awa_k * z)

end function awa_gowdy_pz

!----------------------------------------------------------------
!+
!  Gowdy lambda(t,z) closed form (Babiuc et al. A.28, cos²(kz) term)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_lambda(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: j0v, j1v, coskz, j0_t0, j1_t0

 j0v = awa_bessel_j0(awa_two_pi * t)
 j1v = awa_bessel_j1(awa_two_pi * t)
 coskz = cos(awa_k * z)
 j0_t0 = awa_bessel_j0(awa_two_pi * awa_gowdy_t0)
 j1_t0 = awa_bessel_j1(awa_two_pi * awa_gowdy_t0)
 ! Babiuc et al. (2008) A.28: second term is 2*pi^2*t^2*(J0^2+J1^2), i.e. half of (2*pi)^2.
 awa_gowdy_lambda = -awa_k * t * j0v * j1v * coskz * coskz &
      + 0.5_dp * awa_k * awa_k * t * t * (j0v * j0v + j1v * j1v) &
      - 0.5_dp * awa_k * awa_k * (j0_t0 * j0_t0 + j1_t0 * j1_t0) &
      - awa_k * j0_t0 * j1_t0

end function awa_gowdy_lambda

!----------------------------------------------------------------
!+
!  Time derivative of lambda from the Gowdy constraint (A.21)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_lambdat(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: pt, pz

 pt = awa_gowdy_pt(t, z)
 pz = awa_gowdy_pz(t, z)
 awa_gowdy_lambdat = t * (pt * pt + pz * pz)

end function awa_gowdy_lambdat

!----------------------------------------------------------------
!+
!  Spatial derivative of lambda from the Gowdy constraint (A.22)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_lambdaz(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: pt, pz

 pt = awa_gowdy_pt(t, z)
 pz = awa_gowdy_pz(t, z)
 awa_gowdy_lambdaz = 2._dp * t * pt * pz

end function awa_gowdy_lambdaz

!----------------------------------------------------------------
!+
!  Physical g_xx for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_gxx(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: p

 p = awa_gowdy_p(t, z)
 awa_gowdy_gxx = t * exp(p)

end function awa_gowdy_gxx

!----------------------------------------------------------------
!+
!  Physical g_yy for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_gyy(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: p

 p = awa_gowdy_p(t, z)
 awa_gowdy_gyy = t * exp(-p)

end function awa_gowdy_gyy

!----------------------------------------------------------------
!+
!  Physical g_zz for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_gzz(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: lam

 lam = awa_gowdy_lambda(t, z)
 awa_gowdy_gzz = t**(-0.5_dp) * exp(0.5_dp * lam)

end function awa_gowdy_gzz

!----------------------------------------------------------------
!+
!  Algebraic Gowdy lapse alpha = t^(-1/4) exp(lambda/4)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_alpha(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: lam

 lam = awa_gowdy_lambda(t, z)
 awa_gowdy_alpha = t**(-0.25_dp) * exp(0.25_dp * lam)

end function awa_gowdy_alpha

!----------------------------------------------------------------
!+
!  Time derivative of the Gowdy algebraic lapse alpha(t,z)
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_dalpha_dt(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: alpha, lamt

 alpha = awa_gowdy_alpha(t, z)
 lamt = awa_gowdy_lambdat(t, z)
 awa_gowdy_dalpha_dt = alpha * (-0.25_dp / t + 0.25_dp * lamt)

end function awa_gowdy_dalpha_dt

!----------------------------------------------------------------
!+
!  Physical K_xx for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_kxx(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: p, pt, lam

 p = awa_gowdy_p(t, z)
 pt = awa_gowdy_pt(t, z)
 lam = awa_gowdy_lambda(t, z)
 awa_gowdy_kxx = -0.5_dp * t**(0.25_dp) * exp(-0.25_dp * lam) * exp(p) &
      * (1._dp + t * pt)

end function awa_gowdy_kxx

!----------------------------------------------------------------
!+
!  Physical K_yy for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_kyy(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: p, pt, lam

 p = awa_gowdy_p(t, z)
 pt = awa_gowdy_pt(t, z)
 lam = awa_gowdy_lambda(t, z)
 awa_gowdy_kyy = -0.5_dp * t**(0.25_dp) * exp(-0.25_dp * lam) * exp(-p) &
      * (1._dp - t * pt)

end function awa_gowdy_kyy

!----------------------------------------------------------------
!+
!  Physical K_zz for the expanding polarised Gowdy spacetime
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_kzz(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: lam, lamt

 lam = awa_gowdy_lambda(t, z)
 lamt = awa_gowdy_lambdat(t, z)
 awa_gowdy_kzz = 0.25_dp * t**(-0.25_dp) * exp(0.25_dp * lam) &
      * (t**(-1._dp) - lamt)

end function awa_gowdy_kzz

!----------------------------------------------------------------
!+
!  Trace of the physical extrinsic curvature for Gowdy data
!+
!----------------------------------------------------------------
real(dp) function awa_gowdy_ktrace(t, z)
 real(dp), intent(in) :: t, z
 real(dp) :: gxx, gyy, gzz, kxx, kyy, kzz

 gxx = awa_gowdy_gxx(t, z)
 gyy = awa_gowdy_gyy(t, z)
 gzz = awa_gowdy_gzz(t, z)
 kxx = awa_gowdy_kxx(t, z)
 kyy = awa_gowdy_kyy(t, z)
 kzz = awa_gowdy_kzz(t, z)
 awa_gowdy_ktrace = (kxx / gxx + kyy / gyy + kzz / gzz)

end function awa_gowdy_ktrace

!----------------------------------------------------------------
!+
!  BSSN conformal Gamma^i for a diagonal gtilde with x dependence only
!+
!----------------------------------------------------------------
subroutine awa_bssn_gam_from_diagonal_x(a, b, c, da, db, dc, gamx, gamy, gamz)
 real(dp), intent(in) :: a, b, c, da, db, dc
 real(dp), intent(out) :: gamx, gamy, gamz

 gamx = 0.5_dp * da / (a * a) - 0.5_dp * db / (a * b) - 0.5_dp * dc / (a * c)
 gamy = db / b
 gamz = dc / c

end subroutine awa_bssn_gam_from_diagonal_x

!----------------------------------------------------------------
!+
!  BSSN conformal Gamma^i for a diagonal gtilde with z dependence only
!+
!----------------------------------------------------------------
subroutine awa_bssn_gam_from_diagonal_z(a, b, c, da, db, dc, gamx, gamy, gamz)
 real(dp), intent(in) :: a, b, c, da, db, dc
 real(dp), intent(out) :: gamx, gamy, gamz

 ! BSSN Gamma^i = gtilde^{jk} Gamma^i_{jk} for gtilde = diag(a,b,c) with z
 ! derivatives only. Off-diagonal Christoffels do not contribute to Gamma^x
 ! or Gamma^y; Gamma^z matches the contracted sum below.
 gamx = 0._dp
 gamy = 0._dp
 gamz = 0.5_dp * dc / (c * c) - 0.5_dp * da / (c * a) - 0.5_dp * db / (c * b)

end subroutine awa_bssn_gam_from_diagonal_z

!----------------------------------------------------------------
!+
!  BSSN conformal Gamma^i for the expanding Gowdy solution at (t, z)
!+
!----------------------------------------------------------------
subroutine awa_gowdy_bssn_gam(t, z, gamx, gamy, gamz)
 real(dp), intent(in) :: t, z
 real(dp), intent(out) :: gamx, gamy, gamz
 real(dp) :: gxx, gyy, gzz, detg, chi, dchidz
 real(dp) :: gtilde_xx, gtilde_yy, gtilde_zz
 real(dp) :: dgxx_dz, dgyy_dz, dgzz_dz, pz

 gxx = awa_gowdy_gxx(t, z)
 gyy = awa_gowdy_gyy(t, z)
 gzz = awa_gowdy_gzz(t, z)
 pz = awa_gowdy_pz(t, z)
 dgxx_dz = gxx * pz
 dgyy_dz = -gyy * pz
 dgzz_dz = 0.5_dp * gzz * awa_gowdy_lambdaz(t, z)
 detg = gxx * gyy * gzz
 chi = detg**(-1._dp/3._dp)
 dchidz = -chi / (3._dp * detg) * (gyy * gzz * dgxx_dz + gxx * gzz * dgyy_dz &
      + gxx * gyy * dgzz_dz)
 gtilde_xx = chi * gxx
 gtilde_yy = chi * gyy
 gtilde_zz = chi * gzz
 call awa_bssn_gam_from_diagonal_z(gtilde_xx, gtilde_yy, gtilde_zz, &
      dchidz * gxx + chi * dgxx_dz, dchidz * gyy + chi * dgyy_dz, &
      dchidz * gzz + chi * dgzz_dz, gamx, gamy, gamz)

end subroutine awa_gowdy_bssn_gam

!----------------------------------------------------------------
!+
!  Time derivative of BSSN conformal Gamma^i for expanding Gowdy
!+
!----------------------------------------------------------------
subroutine awa_gowdy_bssn_gam_dt(t, z, dtx, dty, dtz)
 real(dp), intent(in) :: t, z
 real(dp), intent(out) :: dtx, dty, dtz
 real(dp), parameter :: h = 1.d-6
 real(dp) :: gamx_p, gamy_p, gamz_p, gamx_m, gamy_m, gamz_m

 call awa_gowdy_bssn_gam(t + h, z, gamx_p, gamy_p, gamz_p)
 call awa_gowdy_bssn_gam(t - h, z, gamx_m, gamy_m, gamz_m)
 dtx = (gamx_p - gamx_m) / (2._dp * h)
 dty = (gamy_p - gamy_m) / (2._dp * h)
 dtz = (gamz_p - gamz_m) / (2._dp * h)

end subroutine awa_gowdy_bssn_gam_dt

end module awa_analytic
