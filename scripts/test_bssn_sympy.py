#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic BSSN identity checks (SymPy reference)
#--------------------------------------------------------------------------!
"""Verify vacuum 3+1 constraints and Minkowski BSSN RHS identities."""

from __future__ import annotations

import sys
from pathlib import Path

from sympy import Matrix, Rational, symbols, diff, simplify, sin, cos, sqrt

NDIM = 3


def gcomp(i: int, j: int) -> int:
    if i == 0 and j == 0:
        return 0
    if i == 1 and j == 1:
        return 3
    if i == 2 and j == 2:
        return 5
    if (i, j) in {(0, 1), (1, 0)}:
        return 1
    if (i, j) in {(0, 2), (2, 0)}:
        return 2
    return 4


def pack6(t: Matrix) -> list:
    return [t[0, 0], t[0, 1], t[0, 2], t[1, 1], t[1, 2], t[2, 2]]


def unpack6(g6) -> Matrix:
    return Matrix([
        [g6[0], g6[1], g6[2]],
        [g6[1], g6[3], g6[4]],
        [g6[2], g6[4], g6[5]],
    ])


def christoffel(g: Matrix, dg) -> dict:
    ginv = g.inv()
    gamma = {}
    for k in range(NDIM):
        for i in range(NDIM):
            for j in range(NDIM):
                s = 0
                for l in range(NDIM):
                    s += ginv[k, l] * (dg[(j, l, i)] + dg[(i, l, j)] - dg[(i, j, l)])
                gamma[(k, i, j)] = Rational(1, 2) * s
    return gamma


def ricci_tensor(g: Matrix, coords) -> Matrix:
    """3-Ricci tensor R_ij via Christoffel derivatives (full formula)."""
    ginv = g.inv()
    gamma = {}
    for lam in range(NDIM):
        for mu in range(NDIM):
            for nu in range(NDIM):
                s = 0
                for sig in range(NDIM):
                    s += ginv[lam, sig] * (
                        diff(g[nu, sig], coords[mu])
                        + diff(g[mu, sig], coords[nu])
                        - diff(g[mu, nu], coords[sig])
                    )
                gamma[(lam, mu, nu)] = Rational(1, 2) * s
    ricci = Matrix(NDIM, NDIM, lambda i, j: 0)
    for mu in range(NDIM):
        for nu in range(NDIM):
            term = 0
            for lam in range(NDIM):
                term += diff(gamma[(lam, mu, nu)], coords[lam])
                term -= diff(gamma[(lam, mu, lam)], coords[nu])
                for sig in range(NDIM):
                    term += gamma[(lam, lam, sig)] * gamma[(sig, mu, nu)]
                    term -= gamma[(lam, nu, sig)] * gamma[(sig, mu, lam)]
            ricci[mu, nu] = term
    return ricci


def ricci_scalar(g: Matrix, coords) -> object:
    ginv = g.inv()
    ricci = ricci_tensor(g, coords)
    return sum(ginv[i, j] * ricci[i, j] for i in range(NDIM) for j in range(NDIM))


def kij_square(g: Matrix, kij: Matrix) -> object:
  return sum(g.inv()[i, k] * g.inv()[j, l] * kij[k, l] * kij[i, j]
             for i in range(NDIM) for j in range(NDIM)
             for k in range(NDIM) for l in range(NDIM))


def minkowski_constraints_zero() -> None:
    x, y, z = symbols("x y z", real=True)
    coords = [x, y, z]
    g = Matrix.eye(3)
    kij = Matrix.zeros(3)
    k = 0
    r_scalar = ricci_scalar(g, coords)
    ham = r_scalar + k * k - kij_square(g, kij)
    assert simplify(ham) == 0


def schwarzschild_puncture_hamiltonian_small() -> None:
    x, y, z = symbols("x y z", real=True)
    coords = [x, y, z]
    m = 2
    r = sqrt(x * x + y * y + z * z)
    psi = 1 + m / (2 * r)
    chi = psi ** (-4)
    g = Matrix.eye(3) / chi
    kij = Matrix.zeros(3)
    k = 0

    ham = ricci_scalar(g, coords) + k * k - kij_square(g, kij)
    val = float(abs(simplify(ham.subs({x: 4, y: 0, z: 0})).evalf()))
    assert val < 1.0e-10, f"puncture Hamiltonian too large at (4,0,0): {val}"


def minkowski_bssn_rhs_zero() -> None:
    """Chi-BSSN vacuum gauge RHS vanishes for alpha=1, K=0, beta=0."""
    alpha, k = symbols("alpha K", real=True)
    rhs_chi = (alpha * k) / 6
    rhs_alpha = -2 * alpha * k
    subs = {alpha: 1, k: 0}
    assert simplify(rhs_chi.subs(subs)) == 0
    assert simplify(rhs_alpha.subs(subs)) == 0


def main() -> None:
    print("checking Minkowski BSSN constraints = 0...")
    minkowski_constraints_zero()
    print("checking Schwarzschild puncture Hamiltonian ~ 0 at (4,0,0)...")
    schwarzschild_puncture_hamiltonian_small()
    print("checking Minkowski BSSN gauge RHS = 0...")
    minkowski_bssn_rhs_zero()
    print("BSSN symbolic tests passed")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"BSSN symbolic tests failed: {exc}", file=sys.stderr)
        sys.exit(1)
