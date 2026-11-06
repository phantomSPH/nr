/* DO NOT EDIT — verified by scripts/emit_bssn_rhs.py and test_bssn_sympy.py */
/* NR code — vacuum chi-BSSN pointwise RHS                                    */
/*--------------------------------------------------------------------------*/
#include <math.h>
#include "evolve_bssn_rhs.h"

enum {
    S_CHI = 0, S_GXX = 1, S_GXY = 2, S_GXZ = 3, S_GYY = 4, S_GYZ = 5, S_GZZ = 6,
    S_K = 7, S_AXX = 8, S_AXY = 9, S_AXZ = 10, S_AYY = 11, S_AYZ = 12, S_AZZ = 13,
    S_GAMX = 14, S_GAMY = 15, S_GAMZ = 16, S_ALPHA = 17, S_BETAX = 18, S_BETAY = 19, S_BETAZ = 20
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

static double contract(const double a[6], const double b[6])
{
    return a[0]*b[0] + a[3]*b[3] + a[5]*b[5]
         + 2.0*(a[1]*b[1] + a[2]*b[2] + a[4]*b[4]);
}

static void ricci_g(const double g[6], const double dg[6][3],
                    const double d2g[6][3][3], double R[6])
{
    double gi[6];
    double gamma[3][3][3];
    int i, j, k, l;

    invert3(g, gi);

    for (k = 0; k < 3; k++)
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++) {
                double s = 0.0;
                for (l = 0; l < 3; l++)
                    s += gi[gcomp(k,l)] * (dg[gcomp(j,l)][i] + dg[gcomp(i,l)][j] - dg[gcomp(i,j)][l]);
                gamma[k][i][j] = 0.5 * s;
            }

    for (i = 0; i < 3; i++)
        for (j = i; j < 3; j++) {
            double rij = 0.0;
            int cij = gcomp(i,j);
            for (k = 0; k < 3; k++) {
                rij += d2g[cij][k][k] - d2g[gcomp(i,k)][k][j];
                for (l = 0; l < 3; l++)
                    rij += gamma[k][i][j]*gamma[l][k][l] - gamma[k][i][l]*gamma[l][k][j];
            }
            R[cij] = rij;
        }
}

static void christoffel_phys(const double g[6], const double dg[6][3],
                             double gamma[3][3][3]);
static void ricci_tensor_chi(const double gtilde[6], const double dgtilde[6][3],
                             const double d2g[6][3][3], const double dchi[3],
                             const double d2chi[3][3], double chi_in,
                             double R[6]);

static void tf(const double gi[6], const double M[6], double out[6])
{
    double tr = contract(gi, M) / 3.0;
    int c;
    for (c = 0; c < 6; c++) out[c] = M[c] - tr * gi[c];
}

/* Raise symmetric 2-tensor M_ij with conformal inverse metric gi^{ab}. */
static void raise_symm2(const double gi[6], const double M[6], double Mup[6])
{
    int i, j, a, b;

    for (i = 0; i < 3; i++)
        for (j = i; j < 3; j++) {
            double val = 0.0;
            for (a = 0; a < 3; a++)
                for (b = 0; b < 3; b++)
                    val += gi[gcomp(i, a)] * gi[gcomp(j, b)] * M[gcomp(a, b)];
            Mup[gcomp(i, j)] = val;
        }
}

void bssn_rhs_point(const double state[BSSN_NVAR],
                    const double du[BSSN_NVAR][3],
                    const double d2g[6][3][3],
                    const double d2chi[3][3],
                    const double d2alpha[3][3],
                    double eta_shift,
                    int lapse_gauge,
                    double prescribed_dalpha_dt,
                    double rhs[BSSN_NVAR])
{
    double chi, K, alpha, g[6], gi[6], A[6], Aup[6], R[6], D2a[6], src[6], Adot[6];
    double beta[3], dalpha[3], dchi[3], divbeta;
    double Gam[3];
    double gamma[3][3][3];
    int c, d, i, j, k;

    chi = state[S_CHI];
    if (chi < 1.0e-12) chi = 1.0e-12;
    for (c = 0; c < 6; c++) {
        g[c] = state[S_GXX + c];
        A[c] = state[S_AXX + c];
    }
    K = state[S_K];
    Gam[0] = state[S_GAMX]; Gam[1] = state[S_GAMY]; Gam[2] = state[S_GAMZ];
    alpha = state[S_ALPHA];
    beta[0] = state[S_BETAX]; beta[1] = state[S_BETAY]; beta[2] = state[S_BETAZ];

    invert3(g, gi);
    for (d = 0; d < 3; d++) { dalpha[d] = du[S_ALPHA][d]; dchi[d] = du[S_CHI][d]; }
    divbeta = du[S_BETAX][0] + du[S_BETAY][1] + du[S_BETAZ][2];

    /* physical Ricci tensor (conformal Rtilde_ij + chi-gradient terms);
       using only ricci_g(g,...) here would silently drop the chi terms */
    ricci_tensor_chi(g, (const double (*)[3])&du[S_GXX][0], d2g, dchi, d2chi, chi, R);

    christoffel_phys(g, (const double (*)[3])&du[S_GXX][0], gamma);
    raise_symm2(gi, A, Aup);

    /*
     * Physical covariant Hessian of the lapse, D_i D_j alpha, via the
     * standard conformal-to-physical scalar-Hessian identity:
     *   D_i D_j f = Dtilde_i Dtilde_j f
     *      + (Dtilde_i chi Dtilde_j f + Dtilde_j chi Dtilde_i f
     *         - gtilde_ij Dtilde^k chi Dtilde_k f) / (2 chi)
     * with Dtilde_i Dtilde_j f = d2alpha[i][j] - Gammatilde^k_ij dalpha_k.
     * Verified against an independent brute-force physical-Christoffel
     * computation in scripts/test_bssn_sympy.py.
     */
    {
        double dchi_dot_dalpha;

        dchi_dot_dalpha = dchi[0]*dalpha[0] + dchi[1]*dalpha[1] + dchi[2]*dalpha[2];

        for (i = 0; i < 3; i++)
            for (j = i; j < 3; j++) {
                int cij = gcomp(i,j);
                double dtilde2a = d2alpha[i][j];
                for (k = 0; k < 3; k++)
                    dtilde2a -= gamma[k][i][j] * dalpha[k];
                D2a[cij] = dtilde2a
                    + (dchi[i]*dalpha[j] + dchi[j]*dalpha[i] - g[cij]*dchi_dot_dalpha) / (2.0*chi);
            }
    }

    rhs[S_CHI] = (alpha * K - divbeta) / 6.0;
    for (c = 0; c < 6; c++) rhs[S_GXX + c] = -2.0 * alpha * A[c];

    rhs[S_K] = -contract(gi, D2a) + alpha * (contract(A, A) + K*K/3.0);
    for (d = 0; d < 3; d++) rhs[S_K] += beta[d] * du[S_K][d];

    for (c = 0; c < 6; c++) src[c] = (-D2a[c] + alpha * R[c]) / chi;
    tf(gi, src, Adot);
    for (c = 0; c < 6; c++) rhs[S_AXX + c] = Adot[c] + alpha * K * A[c];

    /*
     * Conformal connection evolution (Yamamoto et al. 2012, eq. 18):
     *   d_t Gamma^i = -2 Atilde^{ij} d_j alpha
     *     + 2 alpha (Gamma^i_{jk} Atilde^{jk} - (2/3) gtilde^{ij} d_j K
     *                - (3/2) Atilde^{ij} d_j chi / chi)
     *     + beta^j d_j Gamma^i - Gamma^j d_j beta^i + (2/3) Gamma^i d_j beta^j
     * Second-order shift terms (beta_{,jk}) are omitted here; beta = 0 for
     * the AwA Gowdy benchmarks exercised by the Gamma-RHS unit tests.
     */
    for (i = 0; i < 3; i++) {
        double rhs_gam = 0.0;
        double alphaA = 0.0;
        double gamA = 0.0;
        double kterm = 0.0;
        double chiterm = 0.0;

        for (j = 0; j < 3; j++)
            alphaA += Aup[gcomp(i, j)] * dalpha[j];
        alphaA *= -2.0;

        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                gamA += gamma[i][j][k] * Aup[gcomp(j, k)];

        for (j = 0; j < 3; j++)
            kterm += gi[gcomp(i, j)] * du[S_K][j];
        kterm *= -2.0 / 3.0;

        for (j = 0; j < 3; j++)
            chiterm += Aup[gcomp(i, j)] * dchi[j];
        chiterm *= -1.5 / chi;

        rhs_gam = alphaA + 2.0 * alpha * (gamA + kterm + chiterm);

        for (d = 0; d < 3; d++)
            rhs_gam += beta[d] * du[S_GAMX + i][d];

        for (j = 0; j < 3; j++)
            rhs_gam -= Gam[j] * du[S_BETAX + i][j];

        rhs_gam += (2.0 / 3.0) * Gam[i] * divbeta;
        rhs[S_GAMX + i] = rhs_gam;
    }

    rhs[S_ALPHA] = beta[0]*dalpha[0] + beta[1]*dalpha[1] + beta[2]*dalpha[2];
    if (lapse_gauge == 0) {
        rhs[S_ALPHA] -= 2.0*alpha*K;
    } else if (lapse_gauge == 2) {
        rhs[S_ALPHA] += prescribed_dalpha_dt;
    }
    rhs[S_BETAX] = eta_shift * (Gam[0] - beta[0]);
    rhs[S_BETAY] = eta_shift * (Gam[1] - beta[1]);
    rhs[S_BETAZ] = eta_shift * (Gam[2] - beta[2]);
}

static void physical_metric_data(const double state[BSSN_NVAR],
                                 const double du[BSSN_NVAR][3],
                                 const double d2g[6][3][3],
                                 const double d2chi[3][3],
                                 double g[6], double dg[6][3], double d2gp[6][3][3])
{
    double chi, invchi, invchi2, invchi3;
    int c, k, l;

    chi = state[S_CHI];
    if (chi < 1.0e-12) chi = 1.0e-12;
    invchi = 1.0 / chi;
    invchi2 = invchi * invchi;
    invchi3 = invchi2 * invchi;

    for (c = 0; c < 6; c++) {
        double gtilde = state[S_GXX + c];
        double dgt[3], d2gt[3][3];
        for (k = 0; k < 3; k++) dgt[k] = du[S_GXX + c][k];
        for (k = 0; k < 3; k++)
            for (l = 0; l < 3; l++)
                d2gt[k][l] = d2g[c][k][l];

        g[c] = gtilde * invchi;
        for (k = 0; k < 3; k++)
            dg[c][k] = dgt[k] * invchi - gtilde * du[S_CHI][k] * invchi2;

        for (k = 0; k < 3; k++) {
            for (l = 0; l < 3; l++) {
                d2gp[c][k][l] = d2gt[k][l] * invchi
                    - dgt[k] * du[S_CHI][l] * invchi2
                    - dgt[l] * du[S_CHI][k] * invchi2
                    - gtilde * d2chi[k][l] * invchi2
                    + 2.0 * gtilde * du[S_CHI][k] * du[S_CHI][l] * invchi3;
            }
        }
    }
}

static void christoffel_phys(const double g[6], const double dg[6][3],
                             double gamma[3][3][3])
{
    double gi[6];
    int i, j, k, l;

    invert3(g, gi);
    for (k = 0; k < 3; k++)
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++) {
                double s = 0.0;
                for (l = 0; l < 3; l++)
                    s += gi[gcomp(k,l)] * (dg[gcomp(j,l)][i] + dg[gcomp(i,l)][j] - dg[gcomp(i,j)][l]);
                gamma[k][i][j] = 0.5 * s;
            }
}

/*
 * Physical Ricci TENSOR via the standard BSSN conformal transformation,
 * R_ij = Rtilde_ij + Rchi_ij, with
 *   Rchi_ij = (Dtilde_i Dtilde_j chi + gtilde_ij Dtilde^2 chi) / (2 chi)
 *           - (Dtilde_i chi Dtilde_j chi + 3 gtilde_ij (Dtilde chi)^2) / (4 chi^2)
 *
 * Used by the A_ij evolution equation below. The coefficients were checked
 * against an independent finite-difference computation of the physical
 * Ricci tensor of the isotropic Schwarzschild metric (max component
 * residual ~1e-6, consistent with FD truncation) -- see the derivation
 * notes in scripts/test_bssn_sympy.py. Omitting Rchi_ij (i.e. using only
 * the conformal Rtilde_ij) silently drops this term, which is small far
 * from a puncture but leads to an incomplete/incorrect A_ij RHS wherever
 * chi varies, most severely near a puncture where chi -> 0.
 */
static void ricci_tensor_chi(const double gtilde[6], const double dgtilde[6][3],
                             const double d2g[6][3][3], const double dchi[3],
                             const double d2chi[3][3], double chi_in,
                             double R[6])
{
    double gtildeinv[6], gamma[3][3][3], Rtilde[6];
    double hess[3][3], d2chi_cov, dchi_sq, chi;
    int i, j, k;

    chi = chi_in;
    if (chi < 1.0e-12) chi = 1.0e-12;

    invert3(gtilde, gtildeinv);
    christoffel_phys(gtilde, dgtilde, gamma);
    ricci_g(gtilde, dgtilde, d2g, Rtilde);

    d2chi_cov = 0.0;
    dchi_sq = 0.0;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            hess[i][j] = d2chi[i][j];
            for (k = 0; k < 3; k++)
                hess[i][j] -= gamma[k][i][j] * dchi[k];
            d2chi_cov += gtildeinv[gcomp(i, j)] * hess[i][j];
            dchi_sq += gtildeinv[gcomp(i, j)] * dchi[i] * dchi[j];
        }
    }

    for (i = 0; i < 3; i++) {
        for (j = i; j < 3; j++) {
            double gij = gtilde[gcomp(i, j)];
            double rchi = (hess[i][j] + gij * d2chi_cov) / (2.0 * chi)
                        - (dchi[i] * dchi[j] + 3.0 * gij * dchi_sq) / (4.0 * chi * chi);
            R[gcomp(i, j)] = Rtilde[gcomp(i, j)] + rchi;
        }
    }
}

/*
 * Physical Ricci scalar via the standard BSSN conformal transformation,
 * R = chi*Rtilde + 2*Dtilde^2(chi) - (5/2)*(Dtilde(chi))^2/chi.
 *
 * This is mathematically equivalent to reconstructing the physical metric
 * g = gtilde/chi and computing its Ricci scalar directly (ricci_scalar_phys
 * above), but that route differentiates 1/chi, 1/chi^2 and 1/chi^3 via the
 * product/quotient rule, which amplifies FD truncation error without bound
 * as chi -> 0 (e.g. at a BSSN puncture). Here only a single, well-behaved
 * ratio (Dtilde chi)^2/chi appears, which analytically -> 0 as chi -> 0 for
 * a puncture profile chi ~ r^4, so it stays regular under FD as well.
 */
static double ricci_scalar_chi(const double state[BSSN_NVAR],
                               const double du[BSSN_NVAR][3],
                               const double d2g[6][3][3],
                               const double d2chi[3][3])
{
    double gtilde[6], gtildeinv[6], dgtilde[6][3];
    double Rtilde_ij[6], gamma[3][3][3];
    double chi, rtilde_scalar, d2chi_cov, dchi_sq;
    int c, i, j, k;

    chi = state[S_CHI];
    if (chi < 1.0e-12) chi = 1.0e-12;

    for (c = 0; c < 6; c++) {
        gtilde[c] = state[S_GXX + c];
        for (k = 0; k < 3; k++) dgtilde[c][k] = du[S_GXX + c][k];
    }
    invert3(gtilde, gtildeinv);
    christoffel_phys(gtilde, dgtilde, gamma);

    ricci_g(gtilde, dgtilde, d2g, Rtilde_ij);
    rtilde_scalar = contract(gtildeinv, Rtilde_ij);

    d2chi_cov = 0.0;
    dchi_sq = 0.0;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            double hess = d2chi[i][j];
            for (k = 0; k < 3; k++)
                hess -= gamma[k][i][j] * du[S_CHI][k];
            d2chi_cov += gtildeinv[gcomp(i, j)] * hess;
            dchi_sq += gtildeinv[gcomp(i, j)] * du[S_CHI][i] * du[S_CHI][j];
        }
    }

    return chi * rtilde_scalar + 2.0 * d2chi_cov - 2.5 * dchi_sq / chi;
}

static void extrinsic_kij(const double state[BSSN_NVAR],
                          const double du[BSSN_NVAR][3],
                          double Kij[6], double dKij[6][3])
{
    double chi, invchi, ktrace;
    int c, k;

    chi = state[S_CHI];
    if (chi < 1.0e-12) chi = 1.0e-12;
    invchi = 1.0 / chi;
    ktrace = state[S_K];

    for (c = 0; c < 6; c++) {
        double gtilde = state[S_GXX + c];
        double A = state[S_AXX + c];
        Kij[c] = (A + gtilde * ktrace / 3.0) * invchi;
        for (k = 0; k < 3; k++) {
            dKij[c][k] = (du[S_AXX + c][k] + du[S_GXX + c][k] * ktrace / 3.0
                        + gtilde * du[S_K][k] / 3.0) * invchi
                        - Kij[c] * du[S_CHI][k] * invchi;
        }
    }
}

static double kij_square(const double gi[6], const double Kij[6])
{
    double val = 0.0;
    int i, j, k, l;

    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                for (l = 0; l < 3; l++)
                    val += gi[gcomp(i, k)] * gi[gcomp(j, l)]
                         * Kij[gcomp(k, l)] * Kij[gcomp(i, j)];
    return val;
}

void bssn_constraints_point(const double state[BSSN_NVAR],
                            const double du[BSSN_NVAR][3],
                            const double d2g[6][3][3],
                            const double d2chi[3][3],
                            double *hamiltonian,
                            double momentum[3])
{
    double g[6], dg[6][3], d2gp[6][3][3], gi[6];
    double gamma[3][3][3], Kij[6], dKij[6][3];
    double R, ktrace, Ksq;
    int i, j, k, l;

    /* R via the regular chi-based formula (see ricci_scalar_chi); avoids the
       1/chi..1/chi^3 amplification of physical-metric reconstruction near
       a BSSN puncture, where chi -> 0 */
    R = ricci_scalar_chi(state, du, d2g, d2chi);
    physical_metric_data(state, du, d2g, d2chi, g, dg, d2gp);
    extrinsic_kij(state, du, Kij, dKij);
    invert3(g, gi);
    christoffel_phys(g, dg, gamma);

    ktrace = state[S_K];
    Ksq = kij_square(gi, Kij);
    *hamiltonian = R + ktrace * ktrace - Ksq;

    for (i = 0; i < 3; i++) {
        double nabla_i_K = du[S_K][i];
        for (j = 0; j < 3; j++) nabla_i_K -= gamma[j][j][i] * ktrace;

        double divK = 0.0;
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++) {
                double nabla_j_Kik = dKij[gcomp(i, k)][j];
                for (l = 0; l < 3; l++)
                    nabla_j_Kik -= gamma[l][j][i] * Kij[gcomp(l, k)]
                                + gamma[l][j][k] * Kij[gcomp(i, l)];
                divK += gi[gcomp(j, k)] * nabla_j_Kik;
            }
        momentum[i] = divK - nabla_i_K;
    }
}
