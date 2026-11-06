/* DO NOT EDIT — stamped by scripts/emit_ghg_rhs.py; sanity-checked by scripts/test_ghg_sympy.py */
/* NR code — vacuum 3+1 GHG pointwise RHS (Brown 2011)                         */
/*--------------------------------------------------------------------------*/
#include <math.h>
#include "evolve_ghg_rhs.h"

enum {
    S_GXX = 0, S_GXY = 1, S_GXZ = 2, S_GYY = 3, S_GYZ = 4, S_GZZ = 5,
    S_KXX = 6, S_KXY = 7, S_KXZ = 8, S_KYY = 9, S_KYZ = 10, S_KZZ = 11,
    S_ALPHA = 12, S_BETAX = 13, S_BETAY = 14, S_BETAZ = 15,
    S_PI = 16, S_RHOX = 17, S_RHOY = 18, S_RHOZ = 19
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

static void christoffel(const double g[6], const double dg[6][3],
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
                    s += gi[gcomp(k,l)] * (dg[gcomp(j,l)][i] + dg[gcomp(i,l)][j]
                                         - dg[gcomp(i,j)][l]);
                gamma[k][i][j] = 0.5 * s;
            }
}

/* dgamma[m][k][i][j] = d/dx^m Gamma^k_ij, including the derivative of the
 * inverse metric (-g^{ka}g^{lb} dg_ab/dx^m). Dropping that term is only
 * valid near flat space: it silently breaks both the Hamiltonian-constraint
 * convergence and the physical K_ij RHS (which uses R below) on any
 * genuinely curved slice such as a Schwarzschild puncture. Verified against
 * a finite-difference Christoffel-derivative reference for a generic
 * non-flat metric (see scripts/test_ghg_sympy.py). */
static void christoffel_deriv(const double g[6], const double dg[6][3],
                              const double d2g[6][3][3],
                              double dgamma[3][3][3][3])
{
    double gi[6];
    int i, j, k, l, m, a, b;

    invert3(g, gi);
    for (m = 0; m < 3; m++)
        for (k = 0; k < 3; k++)
            for (i = 0; i < 3; i++)
                for (j = 0; j < 3; j++) {
                    double s = 0.0;
                    for (l = 0; l < 3; l++) {
                        double dgi_kl = 0.0;
                        for (a = 0; a < 3; a++)
                            for (b = 0; b < 3; b++)
                                dgi_kl -= gi[gcomp(k,a)] * gi[gcomp(l,b)] * dg[gcomp(a,b)][m];
                        s += dgi_kl * (dg[gcomp(j,l)][i] + dg[gcomp(i,l)][j] - dg[gcomp(i,j)][l]);
                        s += gi[gcomp(k,l)] * (d2g[gcomp(j,l)][i][m] + d2g[gcomp(i,l)][j][m]
                                              - d2g[gcomp(i,j)][l][m]);
                    }
                    dgamma[m][k][i][j] = 0.5 * s;
                }
}

/* R_ij = d_k Gamma^k_ij - d_j Gamma^k_ik + Gamma^k_kl Gamma^l_ij - Gamma^k_jl Gamma^l_ik
 * (standard Ricci-from-Christoffel formula, valid for any metric). */
static void ricci_g(const double g[6], const double dg[6][3],
                    const double d2g[6][3][3], double R[6])
{
    double gamma[3][3][3];
    double dgamma[3][3][3][3];
    int i, j, k, l;

    christoffel(g, dg, gamma);
    christoffel_deriv(g, dg, d2g, dgamma);

    for (i = 0; i < 3; i++)
        for (j = i; j < 3; j++) {
            double rij = 0.0;
            for (k = 0; k < 3; k++) {
                rij += dgamma[k][k][i][j] - dgamma[j][k][i][k];
                for (l = 0; l < 3; l++)
                    rij += gamma[k][k][l]*gamma[l][i][j] - gamma[k][j][l]*gamma[l][i][k];
            }
            R[gcomp(i,j)] = rij;
        }
}

static double trace_K(const double gi[6], const double K[6])
{
    return contract(gi, K);
}

static double Ksq_contract(const double gi[6], const double K[6])
{
    double val = 0.0;
    int i, j, k, l;
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                for (l = 0; l < 3; l++)
                    val += gi[gcomp(i,k)] * gi[gcomp(j,l)] * K[gcomp(k,l)] * K[gcomp(i,j)];
    return val;
}

static void lower_index(const double g[6], const double vup[3], double v[3])
{
    int i, j;
    for (i = 0; i < 3; i++) {
        v[i] = 0.0;
        for (j = 0; j < 3; j++)
            v[i] += g[gcomp(i,j)] * vup[j];
    }
}

static void raise_index(const double gi[6], const double v[3], double vup[3])
{
    int i, j;
    for (i = 0; i < 3; i++) {
        vup[i] = 0.0;
        for (j = 0; j < 3; j++)
            vup[i] += gi[gcomp(i,j)] * v[j];
    }
}

static void covd2_scalar(const double gamma[3][3][3],
                         const double dphi[3], const double d2phi[3][3],
                         double D2phi[3][3])
{
    int i, j, k;
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++) {
            D2phi[i][j] = d2phi[i][j];
            for (k = 0; k < 3; k++)
                D2phi[i][j] -= gamma[k][i][j] * dphi[k];
        }
}

static double laplacian_scalar(const double gi[6], const double D2phi[3][3])
{
    double val = 0.0;
    int i, j;
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
            val += gi[gcomp(i,j)] * D2phi[i][j];
    return val;
}

static void gamma_contract(const double gi[6], const double gamma[3][3][3],
                           double Gup[3])
{
    int i, j, k;
    for (i = 0; i < 3; i++) {
        Gup[i] = 0.0;
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                Gup[i] += gi[gcomp(j,k)] * gamma[i][j][k];
    }
}

static void lie_g(const double g[6], const double dg[6][3],
                  const double beta[3], const double dbeta[3][3],
                  double lg[6])
{
    int pairs[6][2] = {{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
    int c, k, i, j;
    for (c = 0; c < 6; c++) {
        i = pairs[c][0]; j = pairs[c][1];
        lg[c] = 0.0;
        for (k = 0; k < 3; k++)
            lg[c] += beta[k] * dg[c][k];
        for (k = 0; k < 3; k++) {
            lg[c] += g[gcomp(i,k)] * dbeta[k][j];
            lg[c] += g[gcomp(j,k)] * dbeta[k][i];
        }
    }
}

static void lie_sym_tensor(const double T[6], const double dT[6][3],
                           const double beta[3], const double dbeta[3][3],
                           double lT[6])
{
    int pairs[6][2] = {{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
    int c, k, i, j;
    for (c = 0; c < 6; c++) {
        i = pairs[c][0]; j = pairs[c][1];
        lT[c] = 0.0;
        for (k = 0; k < 3; k++)
            lT[c] += beta[k] * dT[c][k];
        for (k = 0; k < 3; k++) {
            lT[c] += dbeta[i][k] * T[gcomp(k,j)];
            lT[c] += dbeta[j][k] * T[gcomp(k,i)];
        }
    }
}

static void lie_scalar(const double dphi[3], const double beta[3], double *lphi)
{
    int k;
    *lphi = 0.0;
    for (k = 0; k < 3; k++)
        *lphi += beta[k] * dphi[k];
}

static void ghg_geometry(const double state[GHG_NVAR],
                         const double du[GHG_NVAR][3],
                         const double d2g[6][3][3],
                         double g[6], double K[6], double gi[6],
                         double dg[6][3], double dK[6][3],
                         double gamma[3][3][3], double R[6],
                         double *alpha, double beta[3], double *pi, double rho[3],
                         double dalpha[3], double dbeta[3][3])
{
    int c, k;
    for (c = 0; c < 6; c++) {
        g[c] = state[S_GXX + c];
        K[c] = state[S_KXX + c];
        for (k = 0; k < 3; k++) {
            dg[c][k] = du[S_GXX + c][k];
            dK[c][k] = du[S_KXX + c][k];
        }
    }
    *alpha = state[S_ALPHA];
    beta[0] = state[S_BETAX];
    beta[1] = state[S_BETAY];
    beta[2] = state[S_BETAZ];
    *pi = state[S_PI];
    rho[0] = state[S_RHOX];
    rho[1] = state[S_RHOY];
    rho[2] = state[S_RHOZ];
    for (k = 0; k < 3; k++)
        dalpha[k] = du[S_ALPHA][k];
    for (k = 0; k < 3; k++) {
        dbeta[0][k] = du[S_BETAX][k];
        dbeta[1][k] = du[S_BETAY][k];
        dbeta[2][k] = du[S_BETAZ][k];
    }
    invert3(g, gi);
    christoffel(g, dg, gamma);
    ricci_g(g, dg, d2g, R);
}

void ghg_constraints_point(const double state[GHG_NVAR],
                           const double du[GHG_NVAR][3],
                           const double d2g[6][3][3],
                           const double d2alpha[3][3],
                           double *Cperp,
                           double Cvec[3],
                           double *hamiltonian,
                           double momentum[3])
{
    double g[6], K[6], gi[6], dg[6][3], dK[6][3];
    double gamma[3][3][3], R[6], alpha, beta[3], pi, rho[3];
    double dalpha[3], dbeta[3][3], Gup[3], D2alpha[3][3];
    double Ktrace, Ksq, Dalpha[3];
    int i, j, k;

    ghg_geometry(state, du, d2g, g, K, gi, dg, dK, gamma, R,
                 &alpha, beta, &pi, rho, dalpha, dbeta);
    gamma_contract(gi, gamma, Gup);
    Ktrace = trace_K(gi, K);
    Ksq = Ksq_contract(gi, K);
    covd2_scalar(gamma, dalpha, d2alpha, D2alpha);
    for (i = 0; i < 3; i++) {
        Dalpha[i] = dalpha[i];
    }

    *Cperp = pi + Ktrace;
    for (i = 0; i < 3; i++)
        Cvec[i] = -rho[i] + Gup[i];
    *hamiltonian = Ktrace*Ktrace - Ksq + contract(gi, R);

    /* M_i = gamma^jk D_j K_ki - D_i K, with D_i K = d_i (gamma^jk K_jk) */
    for (i = 0; i < 3; i++) {
        double divK = 0.0, dKtr = 0.0;
        int a, b, l;
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++) {
                double DjKki = dK[gcomp(k,i)][j];
                for (l = 0; l < 3; l++)
                    DjKki -= gamma[l][j][k] * K[gcomp(l,i)] + gamma[l][j][i] * K[gcomp(k,l)];
                divK += gi[gcomp(j,k)] * DjKki;
                dKtr += gi[gcomp(j,k)] * dK[gcomp(j,k)][i];
                for (a = 0; a < 3; a++)
                    for (b = 0; b < 3; b++)
                        dKtr -= gi[gcomp(j,a)] * gi[gcomp(k,b)] * dg[gcomp(a,b)][i] * K[gcomp(j,k)];
            }
        momentum[i] = divK - dKtr;
    }
}

void ghg_rhs_point(const double state[GHG_NVAR],
                   const double du[GHG_NVAR][3],
                   const double d2g[6][3][3],
                   const double d2alpha[3][3],
                   const double d2beta[3][3][3],
                   double kappa,
                   double rhs[GHG_NVAR])
{
    double g[6], K[6], gi[6], dg[6][3], dK[6][3];
    double gamma[3][3][3], R[6], alpha, beta[3], pi, rho[3];
    double dalpha[3], dbeta[3][3], Gup[3], Cvec[3], Clow[3];
    double Dalpha[3], D2alpha[3][3], Dalpha_up[3];
    double Ktrace, Ksq, Cperp;
    double perp_g[6], perp_K[6], lg[6], lK[6], lalpha, lpi, lrho[3];
    double dpi[3], drho[3][3];
    int c, i, j, k, l;

    ghg_geometry(state, du, d2g, g, K, gi, dg, dK, gamma, R,
                 &alpha, beta, &pi, rho, dalpha, dbeta);
    gamma_contract(gi, gamma, Gup);
    Ktrace = trace_K(gi, K);
    Ksq = Ksq_contract(gi, K);
    Cperp = pi + Ktrace;
    for (i = 0; i < 3; i++)
        Cvec[i] = -rho[i] + Gup[i];
    lower_index(g, Cvec, Clow);

    covd2_scalar(gamma, dalpha, d2alpha, D2alpha);
    /* Dalpha[] must be fully populated before use: Dalpha_up[i] contracts
     * over all three components of Dalpha[j], not just j<=i, so these two
     * loops cannot be fused (fusing left Dalpha[j>i] uninitialised, which
     * previously produced NaN for the x- and y-components of Dalpha_up). */
    for (i = 0; i < 3; i++) {
        Dalpha[i] = dalpha[i];
    }
    for (i = 0; i < 3; i++) {
        Dalpha_up[i] = 0.0;
        for (j = 0; j < 3; j++)
            Dalpha_up[i] += gi[gcomp(i,j)] * Dalpha[j];
    }

    for (k = 0; k < 3; k++)
        dpi[k] = du[S_PI][k];
    for (i = 0; i < 3; i++)
        for (k = 0; k < 3; k++)
            drho[i][k] = du[S_RHOX + i][k];

    /* eq (8a): dt g_ij = -2 alpha K_ij + L_beta g_ij */
    for (c = 0; c < 6; c++)
        perp_g[c] = -2.0 * alpha * K[c];
    lie_g(g, dg, beta, dbeta, lg);
    for (c = 0; c < 6; c++)
        rhs[S_GXX + c] = perp_g[c] + lg[c];

    /* eq (8b): dt K_ij */
    for (i = 0; i < 3; i++)
        for (j = i; j < 3; j++) {
            int cij = gcomp(i,j);
            double KikKkj = 0.0;
            double symCd = 0.5 * (Clow[i] + Clow[j]);
            for (k = 0; k < 3; k++)
                for (l = 0; l < 3; l++)
                    KikKkj += gi[gcomp(i,k)] * gi[gcomp(j,l)] * K[gcomp(k,l)];
            perp_K[cij] = alpha * (R[cij] - 2.0*KikKkj - pi*K[cij])
                        - D2alpha[i][j]
                        - alpha * symCd
                        - 0.5 * kappa * alpha * g[cij] * Cperp;
        }
    lie_sym_tensor(K, dK, beta, dbeta, lK);
    for (c = 0; c < 6; c++)
        rhs[S_KXX + c] = perp_K[c] + lK[c];

    /* eq (8c): dt alpha = alpha^2 pi + L_beta alpha (H_perp = 0) */
    lie_scalar(dalpha, beta, &lalpha);
    rhs[S_ALPHA] = alpha * alpha * pi + lalpha;

    /* eq (8d): dt beta^i (H^i = 0) */
    for (i = 0; i < 3; i++) {
        rhs[S_BETAX + i] = alpha*alpha*rho[i] - alpha*Dalpha_up[i];
        for (j = 0; j < 3; j++)
            rhs[S_BETAX + i] += beta[j] * dbeta[i][j];
    }

    /* eq (8e): dt pi */
    {
        double perp_pi = -alpha * Ksq + laplacian_scalar(gi, D2alpha);
        for (i = 0; i < 3; i++)
            perp_pi += Cvec[i] * Dalpha[i];
        perp_pi -= 0.5 * kappa * alpha * Cperp;
        lie_scalar(dpi, beta, &lpi);
        rhs[S_PI] = perp_pi + lpi;
    }

    /* eq (8f): dt rho^i */
    for (i = 0; i < 3; i++) {
        double lap_beta = 0.0;
        double Dpi_up = 0.0;
        double Kv[3] = {0.0, 0.0, 0.0};
        double Kgamma = 0.0;
        double perp_rho;
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                lap_beta += gi[gcomp(j,k)] * d2beta[i][j][k];
        for (j = 0; j < 3; j++)
            Dpi_up += gi[gcomp(i,j)] * dpi[j];
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                for (l = 0; l < 3; l++)
                    Kv[i] += gi[gcomp(i,k)] * gi[gcomp(j,l)] * K[gcomp(k,l)] * Dalpha[j];
        for (j = 0; j < 3; j++)
            for (k = 0; k < 3; k++)
                for (l = 0; l < 3; l++)
                    Kgamma += 2.0 * alpha * gi[gcomp(j,k)] * K[gcomp(k,l)] * gamma[i][j][l];
        perp_rho = lap_beta + alpha*Dpi_up - pi*Dalpha_up[i]
                 - 2.0*Kv[i] + Kgamma + kappa*alpha*Cvec[i];
        lie_scalar(drho[i], beta, &lrho[i]);
        rhs[S_RHOX + i] = perp_rho + lrho[i];
    }
}
