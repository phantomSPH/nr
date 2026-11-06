/* DO NOT EDIT — stamped by scripts/emit_ghg_rhs.py; sanity-checked by scripts/test_ghg_sympy.py */
/* NR code — vacuum 3+1 GHG pointwise RHS (Brown 2011)                         */
/*--------------------------------------------------------------------------*/
#ifndef EVOLVE_GHG_RHS_H
#define EVOLVE_GHG_RHS_H

#ifdef __cplusplus
extern "C" {
#endif

#define GHG_NVAR 20

/* state: g_ij(6), K_ij(6), alpha, beta^i(3), pi, rho^i(3) */
void ghg_rhs_point(const double state[GHG_NVAR],
                   const double du[GHG_NVAR][3],
                   const double d2g[6][3][3],
                   const double d2alpha[3][3],
                   const double d2beta[3][3][3],
                   double kappa,
                   double rhs[GHG_NVAR]);

/* harmonic constraints C_perp, C^i and ADM constraints H, M_i */
void ghg_constraints_point(const double state[GHG_NVAR],
                           const double du[GHG_NVAR][3],
                           const double d2g[6][3][3],
                           const double d2alpha[3][3],
                           double *Cperp,
                           double Cvec[3],
                           double *hamiltonian,
                           double momentum[3]);

#ifdef __cplusplus
}
#endif

#endif
