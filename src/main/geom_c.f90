!--------------------------------------------------------------------------!
! NR code — Fortran bindings to generated geometry C kernels
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module geom_c
!
! iso_c_binding wrappers for src/generated/geometry_kernels.c
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, geom_layout, iso_c_binding
!
 use kinds, only: dp
 use geom_layout, only: geom_metric_size, geom_gamma_size, geom_dg_size, geom_d2g_size, &
      geom_metric_index, geom_gamma_index, geom_dg_index, geom_d2g_index
 use iso_c_binding, only: c_double
 implicit none

 public :: geom_inverse_metric
 public :: geom_christoffel
 public :: geom_ricci
 public :: geom_layout_mark
 public :: geom_ricci_scalar

 private

 interface
  ! bind(c) dummy bounds must be literal integers (not imported parameters)
  subroutine geom_inverse_metric_c(gcov, gcon) bind(c, name='geom_inverse_metric')
   import c_double
   real(c_double), intent(in) :: gcov(16)
   real(c_double), intent(out) :: gcon(16)
  end subroutine geom_inverse_metric_c

  subroutine geom_christoffel_c(gcov, dg, gamma) bind(c, name='geom_christoffel')
   import c_double
   real(c_double), intent(in) :: gcov(16)
   real(c_double), intent(in) :: dg(64)
   real(c_double), intent(out) :: gamma(64)
  end subroutine geom_christoffel_c

  subroutine geom_ricci_c(gcov, dg, d2g, ricci) bind(c, name='geom_ricci')
   import c_double
   real(c_double), intent(in) :: gcov(16)
   real(c_double), intent(in) :: dg(64)
   real(c_double), intent(in) :: d2g(256)
   real(c_double), intent(out) :: ricci(16)
  end subroutine geom_ricci_c

  subroutine geom_layout_mark_c(gcov, offset) bind(c, name='geom_layout_mark')
   import c_double
   real(c_double), intent(inout) :: gcov(16)
   real(c_double), intent(in), value :: offset
  end subroutine geom_layout_mark_c
 end interface

contains

!----------------------------------------------------------------
!+
!  Pack gcov(0:3,0:3) into the flat C layout
!+
!----------------------------------------------------------------
subroutine pack_metric(gcov, gc)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(c_double), intent(out) :: gc(geom_metric_size)
 integer :: mu, nu, idx

 do nu = 0, 3
    do mu = 0, 3
       idx = geom_metric_index(mu, nu) + 1
       gc(idx) = real(gcov(mu, nu), kind=c_double)
    enddo
 enddo

end subroutine pack_metric

!----------------------------------------------------------------
!+
!  Unpack flat C layout into gcon(0:3,0:3)
!+
!----------------------------------------------------------------
subroutine unpack_metric(gc, gcon)
 real(c_double), intent(in) :: gc(geom_metric_size)
 real(dp), intent(out) :: gcon(0:3, 0:3)
 integer :: mu, nu, idx

 do nu = 0, 3
    do mu = 0, 3
       idx = geom_metric_index(mu, nu) + 1
       gcon(mu, nu) = real(gc(idx), kind=dp)
    enddo
 enddo

end subroutine unpack_metric

!----------------------------------------------------------------
!+
!  Pack dg(0:3,0:3,0:3) into the flat C layout
!+
!----------------------------------------------------------------
subroutine pack_dg(dg, dgc)
 real(dp), intent(in) :: dg(0:3, 0:3, 0:3)
 real(c_double), intent(out) :: dgc(geom_dg_size)
 integer :: mu, nu, dir, idx

 do dir = 0, 3
    do nu = 0, 3
       do mu = 0, 3
          idx = geom_dg_index(mu, nu, dir) + 1
          dgc(idx) = real(dg(mu, nu, dir), kind=c_double)
       enddo
    enddo
 enddo

end subroutine pack_dg

!----------------------------------------------------------------
!+
!  Pack d2g(0:3,0:3,0:3,0:3) into the flat C layout
!+
!----------------------------------------------------------------
subroutine pack_d2g(d2g, d2gc)
 real(dp), intent(in) :: d2g(0:3, 0:3, 0:3, 0:3)
 real(c_double), intent(out) :: d2gc(geom_d2g_size)
 integer :: mu, nu, d1, d2, idx

 do d2 = 0, 3
    do d1 = 0, 3
       do nu = 0, 3
          do mu = 0, 3
             idx = geom_d2g_index(mu, nu, d1, d2) + 1
             d2gc(idx) = real(d2g(mu, nu, d1, d2), kind=c_double)
          enddo
       enddo
    enddo
 enddo

end subroutine pack_d2g

!----------------------------------------------------------------
!+
!  Unpack flat Christoffel layout into gamma(0:3,0:3,0:3)
!+
!----------------------------------------------------------------
subroutine unpack_gamma(gammac, gamma)
 real(c_double), intent(in) :: gammac(geom_gamma_size)
 real(dp), intent(out) :: gamma(0:3, 0:3, 0:3)
 integer :: lam, mu, nu, idx

 do nu = 0, 3
    do mu = 0, 3
       do lam = 0, 3
          idx = geom_gamma_index(lam, mu, nu) + 1
          gamma(lam, mu, nu) = real(gammac(idx), kind=dp)
       enddo
    enddo
 enddo

end subroutine unpack_gamma

!----------------------------------------------------------------
!+
!  Invert the 4-metric at a point using the generated C kernel
!+
!----------------------------------------------------------------
subroutine geom_inverse_metric(gcov, gcon)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(dp), intent(out) :: gcon(0:3, 0:3)
 real(c_double) :: gc(geom_metric_size), gn(geom_metric_size)

 call pack_metric(gcov, gc)
 call geom_inverse_metric_c(gc, gn)
 call unpack_metric(gn, gcon)

end subroutine geom_inverse_metric

!----------------------------------------------------------------
!+
!  Christoffel symbols at a point from g and first derivatives
!+
!----------------------------------------------------------------
subroutine geom_christoffel(gcov, dg, gamma)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 ! dg(mu,nu,dir) = partial_dir g_mu_nu with dir = 0..3 (t,x,y,z)
 real(dp), intent(in) :: dg(0:3, 0:3, 0:3)
 ! gamma(lam,mu,nu) = Gamma^lam_mu_nu
 real(dp), intent(out) :: gamma(0:3, 0:3, 0:3)
 real(c_double) :: gc(geom_metric_size), dgc(geom_dg_size), gammac(geom_gamma_size)

 call pack_metric(gcov, gc)
 call pack_dg(dg, dgc)
 call geom_christoffel_c(gc, dgc, gammac)
 call unpack_gamma(gammac, gamma)

end subroutine geom_christoffel

!----------------------------------------------------------------
!+
!  Ricci tensor at a point from g and first/second derivatives
!+
!----------------------------------------------------------------
subroutine geom_ricci(gcov, dg, d2g, ricci)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(dp), intent(in) :: dg(0:3, 0:3, 0:3)
 ! d2g(mu,nu,d1,d2) = partial_d1 partial_d2 g_mu_nu
 real(dp), intent(in) :: d2g(0:3, 0:3, 0:3, 0:3)
 real(dp), intent(out) :: ricci(0:3, 0:3)
 real(c_double) :: gc(geom_metric_size), dgc(geom_dg_size)
 real(c_double) :: d2gc(geom_d2g_size), riccic(geom_metric_size)

 call pack_metric(gcov, gc)
 call pack_dg(dg, dgc)
 call pack_d2g(d2g, d2gc)
 call geom_ricci_c(gc, dgc, d2gc, riccic)
 call unpack_metric(riccic, ricci)

end subroutine geom_ricci

!----------------------------------------------------------------
!+
!  Ricci scalar R = g^mu_nu R_mu_nu at a point
!+
!----------------------------------------------------------------
function geom_ricci_scalar(gcov, dg, d2g) result(r_scalar)
 real(dp), intent(in) :: gcov(0:3, 0:3)
 real(dp), intent(in) :: dg(0:3, 0:3, 0:3)
 real(dp), intent(in) :: d2g(0:3, 0:3, 0:3, 0:3)
 real(dp) :: r_scalar
 real(dp) :: gcon(0:3, 0:3), ricci(0:3, 0:3)
 integer :: mu, nu

 call geom_inverse_metric(gcov, gcon)
 call geom_ricci(gcov, dg, d2g, ricci)
 r_scalar = 0._dp
 do nu = 0, 3
    do mu = 0, 3
       r_scalar = r_scalar + gcon(mu, nu) * ricci(mu, nu)
    enddo
 enddo

end function geom_ricci_scalar

!----------------------------------------------------------------
!+
!  Layout test helper: mark gcov with mu + 10*nu (+ offset)
!+
!----------------------------------------------------------------
subroutine geom_layout_mark(gcov, offset)
 real(dp), intent(inout) :: gcov(0:3, 0:3)
 real(dp), intent(in) :: offset
 real(c_double) :: gc(geom_metric_size)

 call pack_metric(gcov, gc)
 call geom_layout_mark_c(gc, real(offset, kind=c_double))
 call unpack_metric(gc, gcov)

end subroutine geom_layout_mark

end module geom_c
