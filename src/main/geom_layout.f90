!--------------------------------------------------------------------------!
! NR code — array layout conventions for Fortran/C geometry kernels
! Copyright (c) 2026 Daniel Price and contributors
! This is free software; you are welcome to redistribute it under the
! terms of the GNU Lesser General Public License, version 2.1 or later
! (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
!--------------------------------------------------------------------------!
module geom_layout
!
! Indexing conventions shared by Fortran callers and generated C kernels.
! All 4x4 tensors use Fortran column-major layout with 0-based mu,nu:
!   idx(mu, nu) = mu + 4*nu  (matches gcov(0:3,0:3) contiguous storage)
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds
!
 use kinds, only: dp
 implicit none

 integer, parameter, public :: geom_ndim = 4
 integer, parameter, public :: geom_metric_size = 16
 integer, parameter, public :: geom_gamma_size = 64
 integer, parameter, public :: geom_dg_size = 64
 integer, parameter, public :: geom_d2g_size = 256

 public :: geom_metric_index
 public :: geom_gamma_index
 public :: geom_dg_index
 public :: geom_d2g_index

contains

!----------------------------------------------------------------
!+
!  Flat index for gcov(mu,nu) or gcon(mu,nu)
!+
!----------------------------------------------------------------
pure integer function geom_metric_index(mu, nu)
 integer, intent(in) :: mu, nu

 geom_metric_index = mu + geom_ndim * nu

end function geom_metric_index

!----------------------------------------------------------------
!+
!  Flat index for Christoffel gamma^lam_mu_nu
!+
!----------------------------------------------------------------
pure integer function geom_gamma_index(lam, mu, nu)
 integer, intent(in) :: lam, mu, nu

 geom_gamma_index = lam + geom_ndim * (mu + geom_ndim * nu)

end function geom_gamma_index

!----------------------------------------------------------------
!+
!  Flat index for dg(mu,nu,dir) = partial_dir g_mu_nu
!+
!----------------------------------------------------------------
pure integer function geom_dg_index(mu, nu, direc)
 integer, intent(in) :: mu, nu, direc

 geom_dg_index = mu + geom_ndim * (nu + geom_ndim * direc)

end function geom_dg_index

!----------------------------------------------------------------
!+
!  Flat index for d2g(mu,nu,d1,d2) = partial_d1 partial_d2 g_mu_nu
!+
!----------------------------------------------------------------
pure integer function geom_d2g_index(mu, nu, d1, d2)
 integer, intent(in) :: mu, nu, d1, d2

 geom_d2g_index = mu + geom_ndim * (nu + geom_ndim * (d1 + geom_ndim * d2))

end function geom_d2g_index

end module geom_layout
