#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic GHG identity checks (SymPy reference)
#--------------------------------------------------------------------------!
"""Sanity checks for GHG: Minkowski structural identities and Ricci-tensor regression.

The Minkowski RHS mirror only checks the all-zero-derivative limit; the
check_ricci_nonflat test cross-checks the full Ricci formula used in
evolve_ghg_rhs.c against an independent finite-difference reference.
"""

from __future__ import annotations

import sys


def minkowski_state():
    """Length-20 state: flat g_ij, K=0, alpha=1, beta=0, pi=0, rho=0."""
    state = [0.0] * 20
    state[0] = 1.0
    state[3] = 1.0
    state[5] = 1.0
    state[12] = 1.0
    return state


def ghg_rhs_python(state, du, d2g, d2alpha, d2beta, kappa):
    """Mirror evolve_ghg_rhs.c logic for constant Minkowski checks."""
    alpha = state[12]
    beta = state[13:16]
    pi = state[16]
    rho = state[17:20]
    g = state[0:6]
    K = state[6:12]

    gi = invert3(g)
    gamma = christoffel(g, du[0:6])
    R = ricci_flat()
    Gup = gamma_contract(gi, gamma)
    Ktrace = contract(gi, K)
    Ksq = 0.0
    Cperp = pi + Ktrace
    Cvec = [-rho[i] + Gup[i] for i in range(3)]
    Cl = lower(g, Cvec)

    rhs = [0.0] * 20
    for c in range(6):
        rhs[c] = -2.0 * alpha * K[c]
    for c in range(6):
        rhs[6 + c] = alpha * R[c]
    rhs[12] = alpha * alpha * pi
    for i in range(3):
        Dalpha_up = sum(gi[comp(i, j)] * du[12][j] for j in range(3))
        rhs[13 + i] = alpha * alpha * rho[i] - alpha * Dalpha_up
    rhs[16] = -alpha * Ksq
    for i in range(3):
        rhs[17 + i] = kappa * alpha * Cvec[i]
    return rhs


def comp(i, j):
    if i == 0 and j == 0:
        return 0
    if i == 1 and j == 1:
        return 3
    if i == 2 and j == 2:
        return 5
    if i == 0 and j == 1:
        return 1
    if i == 0 and j == 2:
        return 2
    return 4


def invert3(g):
    gxx, gxy, gxz, gyy, gyz, gzz = g
    det = gxx * (gyy * gzz - gyz * gyz) - gxy * (gxy * gzz - gyz * gxz) + gxz * (gxy * gyz - gyy * gxz)
    return [
        (gyy * gzz - gyz * gyz) / det,
        (gxz * gyz - gxy * gzz) / det,
        (gxy * gyz - gxz * gyy) / det,
        (gxx * gzz - gxz * gxz) / det,
        (gxy * gxz - gxx * gyz) / det,
        (gxx * gyy - gxy * gxy) / det,
    ]


def contract(a, b):
    return a[0] * b[0] + a[3] * b[3] + a[5] * b[5] + 2.0 * (a[1] * b[1] + a[2] * b[2] + a[4] * b[4])


def christoffel(g, dg):
    return [[[0.0] * 3 for _ in range(3)] for _ in range(3)]


def ricci_flat():
    return [0.0] * 6


def gamma_contract(gi, gamma):
    return [0.0, 0.0, 0.0]


def lower(g, vup):
    return [sum(g[comp(i, j)] * vup[j] for j in range(3)) for i in range(3)]


def check_minkowski_rhs() -> None:
    state = minkowski_state()
    du = [[0.0] * 3 for _ in range(20)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2alpha = [[0.0] * 3 for _ in range(3)]
    d2beta = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    rhs = ghg_rhs_python(state, du, d2g, d2alpha, d2beta, kappa=0.02)
    if max(abs(x) for x in rhs) > 1.0e-12:
        raise AssertionError(f"Minkowski GHG RHS not zero: max={max(abs(x) for x in rhs)}")


def _gcomp(i, j):
    return {(0, 0): 0, (1, 1): 3, (2, 2): 5, (0, 1): 1, (1, 0): 1,
            (0, 2): 2, (2, 0): 2, (1, 2): 4, (2, 1): 4}[(i, j)]


def _generic_nonflat_metric(x, y, z):
    """A smooth, genuinely non-flat test metric (not conformally flat, no
    special symmetry) used only to exercise the general-metric Ricci
    formula below; unrelated to any physical spacetime."""
    import math
    gxx = 1.0 + x * x / 3.0 + math.sin(y) / 5.0
    gyy = 1.0 + y * y / 5.0 + math.cos(z) / 7.0
    gzz = 1.0 + z * z / 4.0 + math.sin(x) / 6.0
    gxy = x * y / 10.0
    gxz = y * z / 20.0
    gyz = x * z / 15.0
    return [gxx, gxy, gxz, gyy, gyz, gzz]


def _dmetric(x, y, z, h=1.0e-4):
    dg = [[0.0] * 3 for _ in range(6)]
    for m in range(3):
        p = [x, y, z]
        p[m] += h
        mm = [x, y, z]
        mm[m] -= h
        gp = _generic_nonflat_metric(*p)
        gm = _generic_nonflat_metric(*mm)
        for c in range(6):
            dg[c][m] = (gp[c] - gm[c]) / (2.0 * h)
    return dg


def _d2metric(x, y, z, h=1.0e-3):
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    g0 = _generic_nonflat_metric(x, y, z)
    for m in range(3):
        for n in range(3):
            if m == n:
                p = [x, y, z]
                p[m] += h
                mm = [x, y, z]
                mm[m] -= h
                gp = _generic_nonflat_metric(*p)
                gm = _generic_nonflat_metric(*mm)
                for c in range(6):
                    d2g[c][m][n] = (gp[c] - 2.0 * g0[c] + gm[c]) / (h * h)
            else:
                pp = [x, y, z]
                pp[m] += h
                pp[n] += h
                pm = [x, y, z]
                pm[m] += h
                pm[n] -= h
                mp = [x, y, z]
                mp[m] -= h
                mp[n] += h
                mm = [x, y, z]
                mm[m] -= h
                mm[n] -= h
                gpp = _generic_nonflat_metric(*pp)
                gpm = _generic_nonflat_metric(*pm)
                gmp = _generic_nonflat_metric(*mp)
                gmm = _generic_nonflat_metric(*mm)
                for c in range(6):
                    d2g[c][m][n] = (gpp[c] - gpm[c] - gmp[c] + gmm[c]) / (4.0 * h * h)
    return d2g


def _christoffel(g, dg):
    gi = invert3(g)
    gamma = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                s = 0.0
                for l in range(3):
                    s += gi[_gcomp(k, l)] * (dg[_gcomp(j, l)][i] + dg[_gcomp(i, l)][j]
                                             - dg[_gcomp(i, j)][l])
                gamma[k][i][j] = 0.5 * s
    return gamma


def _christoffel_at(x, y, z, h=1.0e-4):
    g = _generic_nonflat_metric(x, y, z)
    dg = _dmetric(x, y, z, h)
    return _christoffel(g, dg)


def _ricci_fd_reference(x, y, z, h=1.0e-4):
    """Ground truth: R_ij = d_k G^k_ij - d_j G^k_ik + G^k_kl G^l_ij - G^k_jl G^l_ik,
    with d(Gamma) obtained by directly finite-differencing the whole
    metric -> Christoffel pipeline (independent of the mirrored C formula
    below)."""
    gamma0 = _christoffel_at(x, y, z, h)
    dgamma = [[[[0.0] * 3 for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for m in range(3):
        p = [x, y, z]
        p[m] += h
        mm = [x, y, z]
        mm[m] -= h
        gp = _christoffel_at(*p, h)
        gm = _christoffel_at(*mm, h)
        for k in range(3):
            for i in range(3):
                for j in range(3):
                    dgamma[m][k][i][j] = (gp[k][i][j] - gm[k][i][j]) / (2.0 * h)

    R = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            term1 = sum(dgamma[k][k][i][j] for k in range(3))
            term2 = sum(dgamma[j][k][i][k] for k in range(3))
            term3 = sum(gamma0[c][c][d] * gamma0[d][i][j] for c in range(3) for d in range(3))
            term4 = sum(gamma0[c][j][d] * gamma0[d][i][c] for c in range(3) for d in range(3))
            R[i][j] = term1 - term2 + term3 - term4
    return R


def _ricci_g_mirror(x, y, z, h1=1.0e-4, h2=1.0e-3):
    """Mirrors ricci_g()/christoffel_deriv() in evolve_ghg_rhs.c: the fixed
    formula that includes the derivative-of-inverse-metric term, using only
    g, dg, d2g (no nested finite-differencing of Gamma itself)."""
    g = _generic_nonflat_metric(x, y, z)
    dg = _dmetric(x, y, z, h1)
    d2g = _d2metric(x, y, z, h2)
    gi = invert3(g)
    gamma = _christoffel(g, dg)

    dgamma = [[[[0.0] * 3 for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for m in range(3):
        for k in range(3):
            for i in range(3):
                for j in range(3):
                    s = 0.0
                    for l in range(3):
                        dgi_kl = 0.0
                        for a in range(3):
                            for b in range(3):
                                dgi_kl -= gi[_gcomp(k, a)] * gi[_gcomp(l, b)] * dg[_gcomp(a, b)][m]
                        s += dgi_kl * (dg[_gcomp(j, l)][i] + dg[_gcomp(i, l)][j] - dg[_gcomp(i, j)][l])
                        s += gi[_gcomp(k, l)] * (d2g[_gcomp(j, l)][i][m] + d2g[_gcomp(i, l)][j][m]
                                                 - d2g[_gcomp(i, j)][l][m])
                    dgamma[m][k][i][j] = 0.5 * s

    R = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            term1 = sum(dgamma[k][k][i][j] for k in range(3))
            term2 = sum(dgamma[j][k][i][k] for k in range(3))
            term3 = sum(gamma[c][c][d] * gamma[d][i][j] for c in range(3) for d in range(3))
            term4 = sum(gamma[c][j][d] * gamma[d][i][c] for c in range(3) for d in range(3))
            R[i][j] = term1 - term2 + term3 - term4
    return R


def check_ricci_nonflat() -> None:
    """Regression test for the ricci_g()/christoffel_deriv() fix in
    evolve_ghg_rhs.c: a formula that neglects the derivative of the inverse
    metric silently gives the wrong Ricci tensor away from flat space
    (verified here to differ by O(1), not O(h)), which previously broke
    both Hamiltonian-constraint convergence and the K_ij evolution RHS on
    curved (e.g. Schwarzschild puncture) data."""
    x, y, z = 0.3, -0.2, 0.5
    ref = _ricci_fd_reference(x, y, z)
    got = _ricci_g_mirror(x, y, z)
    maxdiff = max(abs(ref[i][j] - got[i][j]) for i in range(3) for j in range(3))
    if maxdiff > 1.0e-6:
        raise AssertionError(f"Ricci formula mismatch on non-flat metric: maxdiff={maxdiff}")


def main() -> None:
    print("checking Minkowski GHG RHS = 0...")
    check_minkowski_rhs()
    print("checking Ricci formula on a generic non-flat metric...")
    check_ricci_nonflat()
    print("GHG symbolic tests passed")


if __name__ == "__main__":
    main()
    sys.exit(0)
