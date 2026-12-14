#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic BSSN identity checks (SymPy reference)
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Verify vacuum 3+1 constraints, Minkowski BSSN gauge identities, and the
chi-BSSN conformal-connection (Gamma^i) evolution equation (Yamamoto et al.
2012, eq. 18).
"""

from __future__ import annotations

import sys
from math import cos, exp
from pathlib import Path

from sympy import Matrix, Rational, symbols, diff, simplify, sin, sqrt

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


def raise_symm2(ginv: Matrix, M: Matrix) -> Matrix:
    """Raise symmetric 2-tensor M_ij with inverse metric."""
    out = Matrix(NDIM, NDIM, lambda i, j: 0)
    for i in range(NDIM):
        for j in range(NDIM):
            s = 0
            for a in range(NDIM):
                for b in range(NDIM):
                    s += ginv[i, a] * ginv[j, b] * M[a, b]
            out[i, j] = s
    return out


def chi_bssn_gamma_rhs(i: int, chi, alpha, K, g: Matrix, A: Matrix, gamma: dict,
                       dalpha, dK, dchi, beta=None, dGam=None, dbeta=None) -> object:
    """Vacuum chi-BSSN Gamma^i RHS (Yamamoto et al. 2012, eq. 18, beta=0 terms)."""
    if beta is None:
        beta = Matrix(NDIM, 1, lambda r, _: 0)
    if dGam is None:
        dGam = [0, 0, 0]
    if dbeta is None:
        dbeta = Matrix(NDIM, NDIM, lambda r, c: 0)

    ginv = g.inv()
    Aup = raise_symm2(ginv, A)
    divbeta = sum(dbeta[r, c] for r in range(NDIM) for c in range(NDIM))

    alphaA = -2 * sum(Aup[i, j] * dalpha[j] for j in range(NDIM))
    gamA = sum(gamma[(i, j, k)] * Aup[j, k] for j in range(NDIM) for k in range(NDIM))
    kterm = Rational(-2, 3) * sum(ginv[i, j] * dK[j] for j in range(NDIM))
    chiterm = Rational(-3, 2) / chi * sum(Aup[i, j] * dchi[j] for j in range(NDIM))

    rhs = alphaA + 2 * alpha * (gamA + kterm + chiterm)
    for d in range(NDIM):
        rhs += beta[d] * dGam[d]
    for j in range(NDIM):
        rhs -= dGam[j] * dbeta[i, j]
    rhs += Rational(2, 3) * dGam[i] * divbeta
    return simplify(rhs)


def zero_dg() -> dict:
    return {(i, j, k): 0 for i in range(NDIM) for j in range(NDIM) for k in range(NDIM)}


def minkowski_gamma_rhs_zero() -> None:
    """Flat chi-BSSN with alpha=1, K=0, beta=0: d Gamma^i / dt = 0."""
    g = Matrix.eye(NDIM)
    A = Matrix.zeros(NDIM)
    gamma = christoffel(g, zero_dg())
    for i in range(NDIM):
        val = chi_bssn_gamma_rhs(
            i,
            chi=1,
            alpha=1,
            K=0,
            g=g,
            A=A,
            gamma=gamma,
            dalpha=[0, 0, 0],
            dK=[0, 0, 0],
            dchi=[0, 0, 0],
            dGam=[0, 0, 0],
        )
        assert simplify(val) == 0


def _awa_bessel_j0(x: float) -> float:
    from sympy import besselj

    return float(besselj(0, x).evalf())


def _awa_bessel_j1(x: float) -> float:
    from sympy import besselj

    return float(besselj(1, x).evalf())


def _contracted_bssn_gam_from_state(st: dict) -> tuple[float, float, float]:
    """BSSN Gamma^i = gtilde^{jk} Gamma^i_{jk}."""
    ginv = st["g"].inv()
    gamma = st["gamma"]
    out = []
    for i in range(NDIM):
        out.append(float(sum(ginv[j, k] * gamma[(i, j, k)] for j in range(NDIM) for k in range(NDIM))))
    return out[0], out[1], out[2]


def _gowdy_bssn_gam(t: float, z: float) -> tuple[float, float, float]:
    """Contracted BSSN conformal Gamma^i for expanding Gowdy at (t, z)."""
    return _contracted_bssn_gam_from_state(_gowdy_state(t, z))


def _gowdy_lambda(t: float, z: float) -> float:
    twopi = 6.283185307179586
    k = twopi
    t0 = 1.0
    j0v = _awa_bessel_j0(twopi * t)
    j1v = _awa_bessel_j1(twopi * t)
    coskz = cos(k * z)
    j0_t0 = _awa_bessel_j0(twopi * t0)
    j1_t0 = _awa_bessel_j1(twopi * t0)
    return (
        -k * t * j0v * j1v * coskz * coskz
        + 0.5 * k * k * t * t * (j0v * j0v + j1v * j1v)
        - 0.5 * k * k * (j0_t0 * j0_t0 + j1_t0 * j1_t0)
        - k * j0_t0 * j1_t0
    )


def _gowdy_state(t: float, z: float) -> dict:
    """Gowdy BSSN-like point state with analytic z-derivatives (beta = 0)."""
    twopi = 6.283185307179586
    k = twopi
    p = _awa_bessel_j0(twopi * t) * cos(k * z)
    pt = -twopi * _awa_bessel_j1(twopi * t) * cos(k * z)
    pz = -k * _awa_bessel_j0(twopi * t) * sin(k * z)
    lam = _gowdy_lambda(t, z)
    lambdaz = 2.0 * t * pt * pz
    lamt = t * (pt * pt + pz * pz)
    gxx = t * exp(p)
    gyy = t * exp(-p)
    gzz = t ** (-0.5) * exp(0.5 * lam)
    dgxx_dz = gxx * pz
    dgyy_dz = -gyy * pz
    dgzz_dz = 0.5 * gzz * lambdaz
    detg = gxx * gyy * gzz
    chi = detg ** (-1.0 / 3.0)
    dchidz = -chi / (3.0 * detg) * (gyy * gzz * dgxx_dz + gxx * gzz * dgyy_dz + gxx * gyy * dgzz_dz)
    gtxx = chi * gxx
    gtyy = chi * gyy
    gtzz = chi * gzz
    dgtxx_dz = dchidz * gxx + chi * dgxx_dz
    dgtyy_dz = dchidz * gyy + chi * dgyy_dz
    dgtzz_dz = dchidz * gzz + chi * dgzz_dz
    alpha = t ** (-0.25) * exp(0.25 * lam)
    alpha_z = alpha * (0.25 * lambdaz)
    kxx = -0.5 * t ** 0.25 * exp(-0.25 * lam) * exp(p) * (1.0 + t * pt)
    kyy = -0.5 * t ** 0.25 * exp(-0.25 * lam) * exp(-p) * (1.0 - t * pt)
    kzz = 0.25 * t ** (-0.25) * exp(0.25 * lam) * (t ** (-1.0) - lamt)
    ktrace = kxx / gxx + kyy / gyy + kzz / gzz
    axx = chi * (kxx - ktrace * gxx / 3.0)
    ayy = chi * (kyy - ktrace * gyy / 3.0)
    azz = chi * (kzz - ktrace * gzz / 3.0)
    hz = 1.0e-6
    ktrace_z = (_gowdy_ktrace(t, z + hz) - _gowdy_ktrace(t, z - hz)) / (2.0 * hz)
    g = Matrix([[gtxx, 0, 0], [0, gtyy, 0], [0, 0, gtzz]])
    dg = zero_dg()
    dg[(0, 0, 2)] = dgtxx_dz
    dg[(1, 1, 2)] = dgtyy_dz
    dg[(2, 2, 2)] = dgtzz_dz
    gamma = christoffel(g, dg)
    gamx, gamy, gamz = _contracted_bssn_gam_from_state({"g": g, "gamma": gamma})
    A = Matrix([[axx, 0, 0], [0, ayy, 0], [0, 0, azz]])
    return {
        "chi": chi,
        "alpha": alpha,
        "K": ktrace,
        "g": g,
        "A": A,
        "gamma": gamma,
        "dalpha": [0.0, 0.0, alpha_z],
        "dK": [0.0, 0.0, ktrace_z],
        "dchi": [0.0, 0.0, dchidz],
        "dGam": [gamx, gamy, gamz],
    }


def _gowdy_ktrace(t: float, z: float) -> float:
    twopi = 6.283185307179586
    k = twopi
    p = _awa_bessel_j0(twopi * t) * cos(k * z)
    pt = -twopi * _awa_bessel_j1(twopi * t) * cos(k * z)
    lam = _gowdy_lambda(t, z)
    lamt = t * (pt * pt + (-k * _awa_bessel_j0(twopi * t) * sin(k * z)) ** 2)
    gxx = t * exp(p)
    gyy = t * exp(-p)
    gzz = t ** (-0.5) * exp(0.5 * lam)
    kxx = -0.5 * t ** 0.25 * exp(-0.25 * lam) * exp(p) * (1.0 + t * pt)
    kyy = -0.5 * t ** 0.25 * exp(-0.25 * lam) * exp(-p) * (1.0 - t * pt)
    kzz = 0.25 * t ** (-0.25) * exp(0.25 * lam) * (t ** (-1.0) - lamt)
    return kxx / gxx + kyy / gyy + kzz / gzz


def gowdy_gamma_rhs_reference() -> None:
    """Expanding Gowdy at t=1, z=0.1: chi-BSSN Gamma RHS matches FD d Gamma / dt."""
    t_val = 1.0
    z_val = 0.1
    h = 1.0e-6
    st = _gowdy_state(t_val, z_val)
    gx_p, gy_p, gz_p = _gowdy_bssn_gam(t_val + h, z_val)
    gx_m, gy_m, gz_m = _gowdy_bssn_gam(t_val - h, z_val)
    refs = [(gx_p - gx_m) / (2.0 * h), (gy_p - gy_m) / (2.0 * h), (gz_p - gz_m) / (2.0 * h)]

    for i, ref in enumerate(refs):
        rhs = float(
            chi_bssn_gamma_rhs(
                i,
                chi=st["chi"],
                alpha=st["alpha"],
                K=st["K"],
                g=st["g"],
                A=st["A"],
                gamma=st["gamma"],
                dalpha=st["dalpha"],
                dK=st["dK"],
                dchi=st["dchi"],
                dGam=st["dGam"],
            ).evalf()
        )
        assert abs(rhs - ref) < 5.0e-3, f"Gowdy Gamma RHS mismatch i={i}: rhs={rhs}, ref={ref}"
    # x and y components stay zero for this symmetry; only z evolves.
    assert abs(refs[0]) < 1.0e-12 and abs(refs[1]) < 1.0e-12


def main() -> None:
    print("checking Minkowski BSSN constraints = 0...")
    minkowski_constraints_zero()
    print("checking Schwarzschild puncture Hamiltonian ~ 0 at (4,0,0)...")
    schwarzschild_puncture_hamiltonian_small()
    print("checking Minkowski BSSN gauge RHS = 0...")
    minkowski_bssn_rhs_zero()
    print("checking Minkowski chi-BSSN Gamma^i RHS = 0...")
    minkowski_gamma_rhs_zero()
    print("checking Gowdy Gamma^i RHS vs analytic time derivative...")
    gowdy_gamma_rhs_reference()
    print("BSSN symbolic tests passed")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"BSSN symbolic tests failed: {exc}", file=sys.stderr)
        sys.exit(1)
