/* DO NOT EDIT — verified by scripts/emit_z4c_rhs.py and test_z4c_sympy.py */
/* NR code — vacuum Z4c pointwise RHS (generated/hand-maintained C)           */
/*--------------------------------------------------------------------------*/
#ifndef EVOLVE_Z4C_RHS_H
#define EVOLVE_Z4C_RHS_H

#ifdef __cplusplus
extern "C" {
#endif

#define Z4C_NVAR 25

/* state: chi..betaz (21 BSSN-like fields), then Theta, Zx, Zy, Zz */
void z4c_rhs_point(const double state[Z4C_NVAR],
                   const double du[Z4C_NVAR][3],
                   const double d2g[6][3][3],
                   const double d2chi[3][3],
                   const double d2alpha[3][3],
                   const double d2beta[3][3][3],
                   const double matter[10],
                   double eta_shift,
                   int lapse_gauge,
                   double harmonic_f,
                   double prescribed_dalpha_dt,
                   double kappa1,
                   double kappa2,
                   double rhs[Z4C_NVAR]);

/* Z4c constraint fields: H + 2*Theta and M_i + Z_i */
void z4c_constraints_point(const double state[Z4C_NVAR],
                             const double du[Z4C_NVAR][3],
                             const double d2g[6][3][3],
                             const double d2chi[3][3],
                             const double matter[10],
                             double *hamiltonian,
                             double momentum[3]);

#ifdef __cplusplus
}
#endif

#endif
