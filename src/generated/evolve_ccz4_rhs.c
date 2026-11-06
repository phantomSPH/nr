/* DO NOT EDIT — verified by scripts/emit_ccz4_rhs.py and test_ccz4_sympy.py */
/* NR code — vacuum CCZ4 pointwise RHS (extends chi-BSSN with Theta, Z^i)    */
/*--------------------------------------------------------------------------*/
#include <math.h>
#include "evolve_bssn_rhs.h"
#include "evolve_ccz4_rhs.h"

enum {
    S_CHI = 0, S_GXX = 1, S_GXY = 2, S_GXZ = 3, S_GYY = 4, S_GYZ = 5, S_GZZ = 6,
    S_K = 7, S_AXX = 8, S_AXY = 9, S_AXZ = 10, S_AYY = 11, S_AYZ = 12, S_AZZ = 13,
    S_GAMX = 14, S_GAMY = 15, S_GAMZ = 16, S_ALPHA = 17, S_BETAX = 18, S_BETAY = 19, S_BETAZ = 20,
    S_THETA = 21, S_ZX = 22, S_ZY = 23, S_ZZ = 24
};

static int gcomp(int i, int j)
{
    if (i == 0 && j == 0) return 0;
    if (i == 1 && j == 1) return 3;
    if (i == 2 && j == 2) return 5;
    if (i == 0 && j == 1) return 1;
    if (i == 0 && j == 2) return 2;
    if (i == 1 && j == 2) return 4;
    if (i == 1 && j == 0) return 1;
    if (i == 2 && j == 0) return 2;
    return 4;
}

static void invert3(const double g[6], double gi[6])
{
    const double gxx = g[0], gxy = g[1], gxz = g[2];
    const double gyy = g[3], gyz = g[4], gzz = g[5];
    double det = gxx * (gyy * gzz - gyz * gyz)
               - gxy * (gxy * gzz - gyz * gxz)
               + gxz * (gxy * gyz - gyy * gxz);
    if (fabs(det) < 1.0e-30) det = 1.0e-30;
    gi[0] = (gyy * gzz - gyz * gyz) / det;
    gi[1] = (gxz * gyz - gxy * gzz) / det;
    gi[2] = (gxy * gyz - gxz * gyy) / det;
    gi[3] = (gxx * gzz - gxz * gxz) / det;
    gi[4] = (gxy * gxz - gxx * gyz) / det;
    gi[5] = (gxx * gyy - gxy * gxy) / det;
}

static void copy_bssn_state(const double state[CCZ4_NVAR],
                            const double du[CCZ4_NVAR][3],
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
                   double rhs[CCZ4_NVAR])
{
    double bssn_state[21], bssn_du[21][3], bssn_rhs[21];
    double theta, Z[3], alpha, H, Mi[3];
    double g[6], gi[6], Zup[3];
    int c, i;

    copy_bssn_state(state, du, bssn_state, bssn_du);
    bssn_rhs_point(bssn_state, bssn_du, d2g, d2chi, d2alpha, d2beta, matter, eta_shift, lapse_gauge,
                   harmonic_f, prescribed_dalpha_dt, bssn_rhs);
    for (c = 0; c < 21; c++)
        rhs[c] = bssn_rhs[c];

    theta = state[S_THETA];
    Z[0] = state[S_ZX];
    Z[1] = state[S_ZY];
    Z[2] = state[S_ZZ];
    alpha = state[S_ALPHA];

    bssn_constraints_point(bssn_state, bssn_du, d2g, d2chi, matter, &H, Mi);

    /* CCZ4 non-principal constraint coupling (Alic et al. 2011, covariant Z4) */
    rhs[S_K] -= 3.0 * kappa1 * (1.0 + kappa2) * alpha * theta;
    for (c = 0; c < 6; c++)
        rhs[S_AXX + c] -= 2.0 * alpha * theta * state[S_AXX + c];

    for (c = 0; c < 6; c++)
        g[c] = state[S_GXX + c];
    invert3(g, gi);
    for (i = 0; i < 3; i++) {
        Zup[i] = gi[gcomp(i, 0)] * Z[0]
               + gi[gcomp(i, 1)] * Z[1]
               + gi[gcomp(i, 2)] * Z[2];
        rhs[S_GAMX + i] -= 2.0 * kappa1 * alpha * Zup[i];
    }

    /* constraint damping: drive Theta -> -H/2 and Z -> -M when kappa1 > 0 */
    rhs[S_THETA] = alpha * H - kappa1 * (2.0 + kappa2) * alpha * theta;
    rhs[S_ZX] = alpha * Mi[0] - kappa1 * alpha * Z[0];
    rhs[S_ZY] = alpha * Mi[1] - kappa1 * alpha * Z[1];
    rhs[S_ZZ] = alpha * Mi[2] - kappa1 * alpha * Z[2];
}

void ccz4_constraints_point(const double state[CCZ4_NVAR],
                            const double du[CCZ4_NVAR][3],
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
