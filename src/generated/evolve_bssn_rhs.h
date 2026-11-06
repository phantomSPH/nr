/* DO NOT EDIT — verified by scripts/emit_bssn_rhs.py and test_bssn_sympy.py */
/* NR code — vacuum chi-BSSN pointwise RHS (generated/hand-maintained C)    */
/*--------------------------------------------------------------------------*/
#ifndef EVOLVE_BSSN_RHS_H
#define EVOLVE_BSSN_RHS_H

#ifdef __cplusplus
extern "C" {
#endif

#define BSSN_NVAR 21

/* state: chi, gxx..gzz, K, Axx..Azz, Gamx..Gamz, alpha, betax..betaz */
/* du[var][dir], dir = 0,1,2 for x,y,z */
/* d2g[6][dir1][dir2] second derivatives of (gxx,gxy,gxz,gyy,gyz,gzz) */
/* d2chi[dir1][dir2] second derivatives of chi (needed for the physical
   Ricci tensor's chi-gradient terms in the A_ij evolution equation) */
/* d2alpha[dir1][dir2] second derivatives of the lapse alpha (needed for
   the physical covariant Hessian of alpha in the K and A_ij equations) */
void bssn_rhs_point(const double state[BSSN_NVAR],
                    const double du[BSSN_NVAR][3],
                    const double d2g[6][3][3],
                    const double d2chi[3][3],
                    const double d2alpha[3][3],
                    double eta_shift,
                    int lapse_gauge,
                    double prescribed_dalpha_dt,
                    double rhs[BSSN_NVAR]);

/* Vacuum 3+1 constraints: H and M_i at a point (physical spatial metric) */
void bssn_constraints_point(const double state[BSSN_NVAR],
                            const double du[BSSN_NVAR][3],
                            const double d2g[6][3][3],
                            const double d2chi[3][3],
                            double *hamiltonian,
                            double momentum[3]);

#ifdef __cplusplus
}
#endif

#endif
