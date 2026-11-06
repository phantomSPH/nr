/* DO NOT EDIT — verified by scripts/emit_z4c_rhs.py and test_z4c_sympy.py */
/* NR code — vacuum Z4c pointwise RHS (extends chi-BSSN with Theta, Z^i)    */
/*--------------------------------------------------------------------------*/
#include <math.h>
#include "evolve_bssn_rhs.h"
#include "evolve_z4c_rhs.h"

enum {
    S_THETA = 21, S_ZX = 22, S_ZY = 23, S_ZZ = 24
};

static void copy_bssn_state(const double state[Z4C_NVAR],
                            const double du[Z4C_NVAR][3],
                            double bssn_state[21],
                            double bssn_du[21][3])
{
    int v, d;
    for (v = 0; v < 21; v++) {
        bssn_state[v] = state[v];
        for (d = 0; d < 3; d++)
            bssn_du[v][d] = du[v][d];
    }
}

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
                   double rhs[Z4C_NVAR])
{
    double bssn_state[21], bssn_du[21][3], bssn_rhs[21];
    double theta, Z[3], alpha, H, Mi[3];
    int c;

    copy_bssn_state(state, du, bssn_state, bssn_du);
    bssn_rhs_point(bssn_state, bssn_du, d2g, d2chi, d2alpha, d2beta, matter, eta_shift, lapse_gauge,
                   harmonic_f, prescribed_dalpha_dt, bssn_rhs);
    for (c = 0; c < 21; c++)
        rhs[c] = bssn_rhs[c];

    theta = state[S_THETA];
    Z[0] = state[S_ZX];
    Z[1] = state[S_ZY];
    Z[2] = state[S_ZZ];
    alpha = state[17];

    bssn_constraints_point(bssn_state, bssn_du, d2g, d2chi, matter, &H, Mi);

    /* Z4c coupling of Theta and Z^i into the BSSN-like geometry sector */
    rhs[7] += alpha * theta;
    for (c = 0; c < 6; c++)
        rhs[9 + c] -= alpha * theta * bssn_state[9 + c];
    rhs[14] -= 2.0 * alpha * Z[0];
    rhs[15] -= 2.0 * alpha * Z[1];
    rhs[16] -= 2.0 * alpha * Z[2];

    /* constraint damping: drive Theta -> -H/2 and Z -> -M when kappa1 > 0 */
    rhs[S_THETA] = alpha * H - kappa1 * alpha * theta - kappa2 * alpha * theta;
    rhs[S_ZX] = alpha * Mi[0] - kappa1 * alpha * Z[0];
    rhs[S_ZY] = alpha * Mi[1] - kappa1 * alpha * Z[1];
    rhs[S_ZZ] = alpha * Mi[2] - kappa1 * alpha * Z[2];
}

void z4c_constraints_point(const double state[Z4C_NVAR],
                           const double du[Z4C_NVAR][3],
                           const double d2g[6][3][3],
                           const double d2chi[3][3],
                           const double matter[10],
                           double *hamiltonian,
                           double momentum[3])
{
    double bssn_state[21], bssn_du[21][3], H, Mi[3];
    int i;

    copy_bssn_state(state, du, bssn_state, bssn_du);
    bssn_constraints_point(bssn_state, bssn_du, d2g, d2chi, matter, &H, Mi);

    *hamiltonian = H + 2.0 * state[S_THETA];
    for (i = 0; i < 3; i++)
        momentum[i] = Mi[i] + state[S_ZX + i];
}
