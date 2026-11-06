!--------------------------------------------------------------------------!
! NR code — C binding for vacuum CCZ4 RHS kernel
!--------------------------------------------------------------------------!
module ccz4_c
!
! iso_c_binding wrapper for src/generated/evolve_ccz4_rhs.c
!
! Fortran stores arrays column-major (first index fastest); the C kernel
! declares du[NVAR][3], d2g[6][3][3] which are row-major (last index
! fastest). A naive same-shape bind(c) dummy (e.g. du(25,3)) is therefore
! NOT layout-compatible with C's du[25][3] element-for-element. To get
! correct byte-for-byte correspondence we declare the bind(c) interface
! dummies with REVERSED dimension order (du(3,25), d2g(3,3,6)) and
! explicitly transpose into local arrays of that shape before calling,
! following the same flat/packed-array convention used in geom_c.f90 (see
! bssn_c.f90 for the analogous chi-BSSN fix).
!
! :References: None
!
! :Owner: NR developers
!
! :Runtime parameters: None
!
! :Dependencies: kinds, ccz4_layout, iso_c_binding
!
 use kinds, only: dp
 use ccz4_layout, only: ccz4_nvar
 use iso_c_binding, only: c_double, c_int
 implicit none

 public :: ccz4_rhs_point
 public :: ccz4_constraints_point

 private

 interface
  ! Dimensions are REVERSED relative to the C declarations du[25][3] and
  ! d2g[6][3][3] so that Fortran's column-major memory layout matches C's
  ! row-major layout byte-for-byte (see module header comment above).
  subroutine ccz4_rhs_point_c(state, du, d2g, d2chi, d2alpha, d2beta, matter, eta_shift, lapse_gauge, harmonic_f, &
       prescribed_dalpha_dt, kappa1, kappa2, rhs) bind(c, name='ccz4_rhs_point')
   import c_double, c_int
   real(c_double), intent(in) :: state(25)
   real(c_double), intent(in) :: du(3, 25)
   real(c_double), intent(in) :: d2g(3, 3, 6)
   real(c_double), intent(in) :: d2chi(3, 3)
   real(c_double), intent(in) :: d2alpha(3, 3)
   real(c_double), intent(in) :: d2beta(3, 3, 3)
   real(c_double), intent(in) :: matter(10)
   real(c_double), intent(in), value :: eta_shift, harmonic_f, prescribed_dalpha_dt, kappa1, kappa2
   integer(c_int), intent(in), value :: lapse_gauge
   real(c_double), intent(out) :: rhs(25)
  end subroutine ccz4_rhs_point_c

  subroutine ccz4_constraints_point_c(state, du, d2g, d2chi, matter, hamiltonian, momentum) &
       bind(c, name='ccz4_constraints_point')
   import c_double
   real(c_double), intent(in) :: state(25)
   real(c_double), intent(in) :: du(3, 25)
   real(c_double), intent(in) :: d2g(3, 3, 6)
   real(c_double), intent(in) :: d2chi(3, 3)
   real(c_double), intent(in) :: matter(10)
   real(c_double), intent(out) :: hamiltonian
   real(c_double), intent(out) :: momentum(3)
  end subroutine ccz4_constraints_point_c
 end interface

contains

!----------------------------------------------------------------
!+
!  Vacuum CCZ4 RHS at a point via generated C kernel
!+
!----------------------------------------------------------------
subroutine ccz4_rhs_point(state, du, d2g, d2chi, d2alpha, d2beta, matter, eta_shift, lapse_gauge, harmonic_f, &
     prescribed_dalpha_dt, kappa1, kappa2, rhs)
 real(dp), intent(in) :: state(ccz4_nvar)
 real(dp), intent(in) :: du(ccz4_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2chi(3, 3)
 real(dp), intent(in) :: d2alpha(3, 3)
 real(dp), intent(in) :: d2beta(3, 3, 3)
 real(dp), intent(in) :: matter(10)
 real(dp), intent(in) :: eta_shift, harmonic_f, prescribed_dalpha_dt, kappa1, kappa2
 integer, intent(in) :: lapse_gauge
 real(dp), intent(out) :: rhs(ccz4_nvar)
 real(c_double) :: sc(ccz4_nvar), duc(3, ccz4_nvar), d2gc(3, 3, 6), d2chic(3, 3), d2ac(3, 3), rc(ccz4_nvar)
 integer(c_int) :: lapse_c
 real(c_double) :: d2bc(3, 3, 3), matc(10)

 sc = real(state, kind=c_double)
 call transpose_du(du, duc)
 call transpose_d2g(d2g, d2gc)
 d2chic = transpose(real(d2chi, kind=c_double))
 d2ac = transpose(real(d2alpha, kind=c_double))
 lapse_c = int(lapse_gauge, kind=c_int)
 call transpose_d2beta(d2beta, d2bc)
 matc = real(matter, kind=c_double)
 call ccz4_rhs_point_c(sc, duc, d2gc, d2chic, d2ac, d2bc, matc, real(eta_shift, kind=c_double), lapse_c, &
      real(harmonic_f, kind=c_double), real(prescribed_dalpha_dt, kind=c_double), real(kappa1, kind=c_double), &
      real(kappa2, kind=c_double), rc)
 rhs = real(rc, kind=dp)

end subroutine ccz4_rhs_point

!----------------------------------------------------------------
!+
!  CCZ4 Hamiltonian and momentum constraint fields at a point
!+
!----------------------------------------------------------------
subroutine ccz4_constraints_point(state, du, d2g, d2chi, matter, hamiltonian, momentum)
 real(dp), intent(in) :: state(ccz4_nvar)
 real(dp), intent(in) :: du(ccz4_nvar, 3)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(dp), intent(in) :: d2chi(3, 3)
 real(dp), intent(in) :: matter(10)
 real(dp), intent(out) :: hamiltonian
 real(dp), intent(out) :: momentum(3)
 real(c_double) :: sc(ccz4_nvar), duc(3, ccz4_nvar), d2gc(3, 3, 6), d2chic(3, 3)
 real(c_double) :: hc, mc(3), matc(10)

 sc = real(state, kind=c_double)
 call transpose_du(du, duc)
 call transpose_d2g(d2g, d2gc)
 d2chic = transpose(real(d2chi, kind=c_double))
 matc = real(matter, kind=c_double)
 call ccz4_constraints_point_c(sc, duc, d2gc, d2chic, matc, hc, mc)
 hamiltonian = real(hc, kind=dp)
 momentum = real(mc, kind=dp)

end subroutine ccz4_constraints_point

!----------------------------------------------------------------
!+
!  Reorder du(nvar,3) [Fortran column-major] into du(3,nvar) so its
!  memory layout matches the C kernel's row-major du[nvar][3]
!+
!----------------------------------------------------------------
subroutine transpose_du(du, duc)
 real(dp), intent(in) :: du(ccz4_nvar, 3)
 real(c_double), intent(out) :: duc(3, ccz4_nvar)
 integer :: iv, d

 do iv = 1, ccz4_nvar
    do d = 1, 3
       duc(d, iv) = real(du(iv, d), kind=c_double)
    enddo
 enddo

end subroutine transpose_du

!----------------------------------------------------------------
!+
!  Reorder d2g(6,3,3) [Fortran column-major] into d2g(3,3,6) so its
!  memory layout matches the C kernel's row-major d2g[6][3][3]
!+
!----------------------------------------------------------------
subroutine transpose_d2g(d2g, d2gc)
 real(dp), intent(in) :: d2g(6, 3, 3)
 real(c_double), intent(out) :: d2gc(3, 3, 6)
 integer :: c, k, l

 do c = 1, 6
    do k = 1, 3
       do l = 1, 3
          d2gc(l, k, c) = real(d2g(c, k, l), kind=c_double)
       enddo
    enddo
 enddo

end subroutine transpose_d2g

!----------------------------------------------------------------
!+
!  Reorder d2beta(i,a,b) [Fortran column-major] into d2bc(b,a,i) so its
!  memory layout matches the C kernel's row-major d2beta[i][a][b]
!+
!----------------------------------------------------------------
subroutine transpose_d2beta(d2beta, d2bc)
 real(dp), intent(in) :: d2beta(3, 3, 3)
 real(c_double), intent(out) :: d2bc(3, 3, 3)
 integer :: i, a, b

 do i = 1, 3
    do a = 1, 3
       do b = 1, 3
          d2bc(b, a, i) = real(d2beta(i, a, b), kind=c_double)
       enddo
    enddo
 enddo

end subroutine transpose_d2beta

end module ccz4_c
