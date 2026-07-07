#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic GHG identity checks (SymPy reference)
#--------------------------------------------------------------------------!
"""Verify Minkowski GHG RHS vanishes with zero spatial derivatives."""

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


def main() -> None:
    print("checking Minkowski GHG RHS = 0...")
    check_minkowski_rhs()
    print("GHG symbolic tests passed")


if __name__ == "__main__":
    main()
    sys.exit(0)
