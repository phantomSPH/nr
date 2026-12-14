#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic geometry identity checks (SymPy reference)
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Verify Minkowski and Schwarzschild vacuum identities used in geometry tests."""

from __future__ import annotations

import sys
from pathlib import Path

from sympy import Matrix, Rational, symbols, diff, simplify, sin, cos

NDIM = 4


def minkowski_ricci_zero() -> None:
    g = Matrix([
        [-1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    assert g.inv() == g
    gamma = christoffel_from_matrix(g)
    ricci = ricci_from_christoffel(gamma)
    assert simplify(ricci) == Matrix(NDIM, NDIM, lambda i, j: 0)


def schwarzschild_isotropic_ricci_zero() -> None:
    t, x, y, z = symbols("t x y z", real=True)
    coords = [t, x, y, z]
    m = 2
    r = (x**2 + y**2 + z**2) ** Rational(1, 2)
    psi = 1 + m / (2 * r)
    gtt = -((1 - m / (2 * r)) / psi) ** 2
    gxx = psi**4
    g = Matrix([
        [gtt, 0, 0, 0],
        [0, gxx, 0, 0],
        [0, 0, gxx, 0],
        [0, 0, 0, gxx],
    ])
    ricci = ricci_from_metric(g, coords)
    subs = {t: 0, x: 4, y: 0, z: 0}
    r_val = float(simplify(ricci.subs(subs)).norm())
    assert r_val < 1.0e-10, f"Schwarzschild Ricci norm too large: {r_val}"


def christoffel_from_matrix(g: Matrix) -> dict:
    ginv = g.inv()
    coords = [symbols(f"x{i}") for i in range(NDIM)]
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
    return gamma


def ricci_from_christoffel(gamma: dict) -> Matrix:
    coords = [symbols(f"x{i}") for i in range(NDIM)]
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


def ricci_from_metric(g: Matrix, coords) -> Matrix:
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


def main() -> int:
    print("checking Minkowski Ricci = 0...")
    minkowski_ricci_zero()
    print("checking Schwarzschild isotropic Ricci ~ 0 at (4,0,0)...")
    schwarzschild_isotropic_ricci_zero()
    print("geometry symbolic tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
