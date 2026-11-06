/* DO NOT EDIT — verified by scripts/emit_ccz4_rhs.py and test_ccz4_sympy.py */
/* NR code — vacuum CCZ4 pointwise RHS (generated/hand-maintained C)           */
/*--------------------------------------------------------------------------*/
#ifndef EVOLVE_CCZ4_RHS_H
#define EVOLVE_CCZ4_RHS_H

#ifdef __cplusplus
extern "C" {
#endif

#define CCZ4_NVAR 25

/* state: chi..betaz (21 BSSN-like fields), then Theta, Zx, Zy, Zz */
void ccz4_rhs_point(const double state[CCZ4_NVAR],
                   const double du[CCZ4_NVAR][3],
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
                   double rhs[CCZ4_NVAR]);

/* CCZ4 constraint fields: H + 2*Theta and M_i + Z_i */
void ccz4_constraints_point(const double state[CCZ4_NVAR],
                              const double du[CCZ4_NVAR][3],
                              const double d2g[6][3][3],
                              const double d2chi[3][3],
                              const double matter[10],
                              double *hamiltonian,
                              double momentum[3]);

#ifdef __cplusplus
}
#endif

#endif
