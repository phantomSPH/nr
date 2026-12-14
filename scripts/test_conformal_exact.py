#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — test the BSSN, Z4c and CCZ4 C kernels against exact solutions
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Check the compiled RHS and constraint kernels against exact solutions.

Each test spacetime is a known solution written in time-dependent, fully
three-dimensional coordinates xbar^mu = x^mu + eps phi^mu(x), so that the
lapse, shift, metric and extrinsic curvature are non-trivial in every
component. The evolved variables and their exact derivatives are computed
with mpmath at high precision. At a point, the kernel's RHS for every
non-gauge variable must equal its exact time derivative, and the
constraints must vanish.

  1. Schwarzschild (isotropic, M = 1): vacuum, curved, with lapse and shift
  2. FLRW dust (Einstein-de Sitter): rho, S_i and S_ij all non-zero

For CCZ4, which is the conformal decomposition of the damped covariant Z4
system (Alic et al. 2012), the test also uses a non-zero vector field Z_mu.
Any metric g and field Z satisfy the damped Z4 equations

  E_ab = R_ab + D_a Z_b + D_b Z_a + kappa1 [n_a Z_b + n_b Z_a - (1+kappa2) g_ab n.Z]
       = 8 pi (T_ab - g_ab T/2)

with the effective source 8 pi T_ab = E_ab - g_ab E/2, so this checks all the
Theta, Z and damping terms (Theta = n.Z with n_a = (alpha,0,0,0), as in Alic
et al.). Z4c drops some non-principal Z terms by construction, so it is only
checked on solutions with Z = 0.

The kernels are compiled from src/generated (or $NR_GENERATED_DIR) with $CC
(default cc).
"""

from __future__ import annotations

import ctypes
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

import mpmath as mp

mp.mp.dps = 40
EPS = mp.mpf("0.1")
EPS_Z = mp.mpf("0.05")
COMPS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
KAPPA = (0.3, 0.2, 1.0)  # damping coefficients; kappa3 = 1 is the covariant CCZ4
TOL_RHS = 1.0e-12   # relative to the largest exact time derivative
TOL_CON = 1.0e-12   # relative to the size of the terms in the constraints
NVAR = {'bssn': 21, 'z4c': 22, 'ccz4': 22}

# coordinate perturbation phi^mu = f_mu(k_mu . x), with f = sin or cos
WAVES = [(mp.sin, mp.cos, (0.4, 0.7, 0.3, -0.5)),
         (mp.cos, lambda a: -mp.sin(a), (0.3, 0.4, -0.6, 0.2)),
         (mp.sin, mp.cos, (-0.6, 0.5, 0.8, 0.3)),
         (mp.cos, lambda a: -mp.sin(a), (0.5, -0.3, 0.4, 0.9))]


def schwarzschild(xb):
    """Isotropic Schwarzschild metric (M = 1) and zero stress-energy."""
    r = mp.sqrt(xb[1]**2 + xb[2]**2 + xb[3]**2)
    psi = 1 + 1 / (2 * r)
    lapse = (1 - 1 / (2 * r)) / psi
    g = mp.diag([-lapse**2, psi**4, psi**4, psi**4])
    return g, mp.zeros(4, 4)


def flrw_dust(xb):
    """Einstein-de Sitter metric a = t^(2/3) and dust stress-energy T_ab = rho u_a u_b."""
    t = xb[0]
    a = t**(mp.mpf(2) / 3)
    rho = 1 / (6 * mp.pi * t**2)
    g = mp.diag([-1, a**2, a**2, a**2])
    T = mp.zeros(4, 4)
    T[0, 0] = rho
    return g, T


def zfield(x):
    """A smooth vector field Z_mu for the Z4 tests."""
    t, X, Y, Zc = x
    return [EPS_Z * mp.sin(0.3 * X - 0.2 * Y + 0.5 * t), EPS_Z * mp.cos(0.4 * Y + 0.3 * Zc - 0.2 * t),
            EPS_Z * mp.sin(0.5 * Zc + 0.2 * X + 0.3 * t), EPS_Z * mp.cos(0.6 * X + 0.1 * Zc - 0.4 * t)]


def cached(f):
    """Cache f by point and working precision (mpmath.diff raises the precision)."""
    fc = lru_cache(maxsize=None)(lambda prec, *x: f(*x))
    return lambda *x: fc(mp.mp.prec, *x)


def deriv(f, x, *dirs):
    """partial derivative of f at x along the given coordinate directions (0 = t)"""
    order = [0, 0, 0, 0]
    for d in dirs:
        order[d] += 1
    return mp.diff(f, x, tuple(order))


class Spacetime:
    """3+1 and conformal variables of a 4-metric (and optional Z field), with
    derivatives by mpmath"""

    def __init__(self, base, use_z=False):
        self.base = base
        self.use_z = use_z
        self.g4 = cached(self._g4)
        self.conf = cached(self._conf)
        self.gamma4 = cached(self._gamma4)
        self.kij = cached(self._kij)
        self.state_bssn = cached(self._state_bssn)

    def _g4(self, *x):
        """metric and stress-energy in the perturbed coordinates x"""
        xb = [x[m] + EPS * WAVES[m][0](sum(k * xi for k, xi in zip(WAVES[m][2], x))) for m in range(4)]
        J = mp.matrix(4, 4)
        for m in range(4):
            arg = sum(k * xi for k, xi in zip(WAVES[m][2], x))
            for n in range(4):
                J[m, n] = (1 if m == n else 0) + EPS * WAVES[m][1](arg) * WAVES[m][2][n]
        gb, Tb = self.base(xb)
        return J.T * gb * J, J.T * Tb * J

    def zcov(self, *x):
        return zfield(x) if self.use_z else [mp.mpf(0)] * 4

    def adm(self, *x):
        """lapse, shift beta^i, beta_i, gamma_ij and gamma^ij at x"""
        g = self.g4(*x)[0]
        gam = mp.matrix([[g[i, j] for j in range(1, 4)] for i in range(1, 4)])
        gi = gam**-1
        bd = [g[0, i] for i in range(1, 4)]
        bu = [sum(gi[i, j] * bd[j] for j in range(3)) for i in range(3)]
        alpha = mp.sqrt(sum(bu[i] * bd[i] for i in range(3)) - g[0, 0])
        return alpha, bu, bd, gam, gi

    def _conf(self, *x):
        """chi and gtilde_ij (no derivatives needed)"""
        gam = self.adm(*x)[3]
        chi = mp.det(gam)**(-mp.mpf(1) / 3)
        return [chi] + [chi * gam[i, j] for (i, j) in COMPS]

    def _gamma4(self, *x):
        """4D Christoffels Gamma^a_bc"""
        g = self.g4(*x)[0]
        gi = g**-1
        dg = [[[deriv(lambda *y, a=a, b=b: self.g4(*y)[0][a, b], x, c) for c in range(4)]
               for b in range(4)] for a in range(4)]
        return [[[sum(gi[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(4)) / 2
                  for c in range(4)] for b in range(4)] for a in range(4)]

    def _kij(self, *x):
        """extrinsic curvature K_ij = -(d_t gamma_ij - D_i beta_j - D_j beta_i) / (2 alpha)"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        dg = lambda a, b, c: deriv(lambda *y: self.g4(*y)[0][a, b], x, c)
        dgam = lambda i, j, k: dg(i + 1, j + 1, k + 1)
        chr1 = lambda l, i, j: (dgam(l, i, j) + dgam(l, j, i) - dgam(i, j, l)) / 2
        Dbeta = lambda i, j: dg(0, j + 1, i + 1) - sum(
            sum(gi[k, l] * chr1(l, i, j) for l in range(3)) * bd[k] for k in range(3))
        Kij = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                Kij[i, j] = -(dgam(i, j, -1) - Dbeta(i, j) - Dbeta(j, i)) / (2 * alpha)
        return Kij

    def ricci4(self, *x):
        """4D Ricci tensor R_bd"""
        Gam = self.gamma4(*x)
        dGam = lambda a, b, c, d: deriv(lambda *y: self.gamma4(*y)[a][b][c], x, d)
        ric = mp.matrix(4, 4)
        for b in range(4):
            for d in range(4):
                ric[b, d] = sum(dGam(a, b, d, a) - dGam(a, b, a, d)
                                + sum(Gam[a][a][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][a] for e in range(4))
                                for a in range(4))
        return ric

    def _state_bssn(self, *x):
        """chi, gt_ij, K, At_ij, Gt^i_d, alpha, beta^i, Theta and gt^ij Z_j at x"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        g4 = self.g4(*x)[0]
        Kij = self.kij(*x)
        K = sum(gi[i, j] * Kij[i, j] for i in range(3) for j in range(3))
        conf = self.conf(*x)
        chi = conf[0]
        A = [chi * (Kij[i, j] - gam[i, j] * K / 3) for (i, j) in COMPS]
        gt = mp.matrix([[conf[1 + COMPS.index((min(i, j), max(i, j)))] for j in range(3)] for i in range(3)])
        gti = gt**-1
        dgt = [[deriv(lambda *y, c=c: self.conf(*y)[1 + c], x, k + 1) for k in range(3)] for c in range(6)]
        dgtf = lambda i, j, k: dgt[COMPS.index((min(i, j), max(i, j)))][k]
        Gam = [sum(gti[i, l] * gti[j, k] * (dgtf(l, j, k) + dgtf(l, k, j) - dgtf(j, k, l)) / 2
                   for j in range(3) for k in range(3) for l in range(3)) for i in range(3)]
        # Theta = n_a Z^a with n_a = (alpha, 0, 0, 0), and gt^ij Z_j
        Z = self.zcov(*x)
        g4i = g4**-1
        theta = alpha * sum(g4i[0, b] * Z[b] for b in range(4))
        gZ = [sum(gti[i, j] * Z[j + 1] for j in range(3)) for i in range(3)]
        return [chi] + conf[1:] + [K] + A + Gam + [alpha] + bu + [theta] + gZ

    def state(self, form, *x):
        """the evolved variables of a formulation at x"""
        s = self.state_bssn(*x)
        theta, gZ = s[21], s[22:25]
        if form == 'bssn':
            return s[:21]
        # Z4c and CCZ4 evolve Gt^i_d + 2 gt^ij Z_j; Z4c evolves Khat = K - 2 Theta
        gam = [s[14 + i] + 2 * gZ[i] for i in range(3)]
        if form == 'z4c':
            return s[:7] + [s[7] - 2 * theta] + s[8:14] + gam + s[17:21] + [theta]
        return s[:14] + gam + s[17:21] + [theta]

    def matter(self, *x):
        """rho, S_i, S_ij (physical, covariant) at x, from the (effective) stress-energy"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        T = self.teff(*x)
        n = [1 / alpha] + [-b / alpha for b in bu]
        rho = sum(n[a] * n[b] * T[a, b] for a in range(4) for b in range(4))
        S = [-sum(n[a] * T[a, i + 1] for a in range(4)) for i in range(3)]
        return [rho] + S + [T[i + 1, j + 1] for (i, j) in COMPS]

    def teff(self, *x):
        """stress-energy of the base solution, or the effective source of the damped
        Z4 equations for the metric and Z field"""
        g, T = self.g4(*x)
        if not self.use_z:
            return T
        Gam = self.gamma4(*x)
        ric = self.ricci4(*x)
        Z = self.zcov(*x)
        dZ = [[deriv(lambda *y, b=b: self.zcov(*y)[b], x, a) for b in range(4)] for a in range(4)]
        DZ = lambda a, b: dZ[a][b] - sum(Gam[c][a][b] * Z[c] for c in range(4))
        alpha = self.adm(*x)[0]
        n = [alpha, 0, 0, 0]
        gi = g**-1
        nZ = sum(gi[a, b] * n[a] * Z[b] for a in range(4) for b in range(4))
        k1, k2 = KAPPA[0], KAPPA[1]
        E = mp.matrix(4, 4)
        for a in range(4):
            for b in range(4):
                E[a, b] = ric[a, b] + DZ(a, b) + DZ(b, a) + k1 * (n[a] * Z[b] + n[b] * Z[a] - (1 + k2) * g[a, b] * nZ)
        trE = sum(gi[a, b] * E[a, b] for a in range(4) for b in range(4))
        return (E - g * trE / 2) / (8 * mp.pi)


def kernel_inputs(st: Spacetime, form: str, x):
    """Kernel inputs (flattened, C row-major) and exact time derivatives at x."""
    nvar = NVAR[form]
    var = lambda v: (lambda *y: st.state(form, *y)[v])
    state = [float(v) for v in st.state(form, *x)]
    du = [float(deriv(var(v), x, d + 1)) for v in range(nvar) for d in range(3)]
    gtc = lambda c: (lambda *y: st.conf(*y)[1 + c])
    d2g = [float(deriv(gtc(c), x, a + 1, b + 1)) for c in range(6) for a in range(3) for b in range(3)]
    d2chi = [float(deriv(lambda *y: st.conf(*y)[0], x, a + 1, b + 1)) for a in range(3) for b in range(3)]
    alp = lambda *y: st.adm(*y)[0]
    d2alpha = [float(deriv(alp, x, a + 1, b + 1)) for a in range(3) for b in range(3)]
    d2beta = [float(deriv(lambda *y, i=i: st.adm(*y)[1][i], x, a + 1, b + 1))
              for i in range(3) for a in range(3) for b in range(3)]
    matter = [float(m) for m in st.matter(*x)]
    # non-gauge variables: all but alpha and beta^i (17..20)
    checked = list(range(17)) + list(range(21, nvar))
    exact = {v: float(deriv(var(v), x, 0)) for v in checked}
    return state, du, d2g, d2chi, d2alpha, d2beta, matter, exact


def compile_kernels(tmp: Path) -> dict:
    root = Path(__file__).resolve().parents[1]
    gen = Path(os.environ.get("NR_GENERATED_DIR", root / "src" / "generated"))
    cc = os.environ.get("CC", "cc")
    libs = {}
    for form in NVAR:
        lib = tmp / f"lib{form}.so"
        subprocess.run([cc, "-O1", "-shared", "-fPIC", f"-I{gen}", "-o", str(lib),
                        str(gen / f"evolve_{form}_rhs.c")], check=True)
        libs[form] = ctypes.CDLL(str(lib))
    return libs


def carr(vals):
    return (ctypes.c_double * len(vals))(*vals)


def check(lib, form: str, name: str, st: Spacetime, x) -> None:
    nvar = NVAR[form]
    state, du, d2g, d2chi, d2alpha, d2beta, matter, exact = kernel_inputs(st, form, x)
    rhs = (ctypes.c_double * nvar)()
    getattr(lib, f"{form}_rhs_point")(carr(state), carr(du), carr(d2g), carr(d2chi), carr(d2alpha),
                                      carr(d2beta), carr(matter), carr(KAPPA), ctypes.c_double(0.0),
                                      ctypes.c_int(1), ctypes.c_double(1.0), ctypes.c_double(0.0), rhs)
    scale = max(abs(e) for e in exact.values())
    err = max(abs(rhs[v] - e) for v, e in exact.items()) / scale
    print(f"  {form} {name}: max |rhs - d_t exact| / max|d_t exact| = {err:.2e}")
    assert err < TOL_RHS, f"{form} {name}: RHS does not match exact solution"

    ncon = 4 if form == 'bssn' else 8
    con = (ctypes.c_double * ncon)()
    getattr(lib, f"{form}_constraints_point")(carr(state), carr(du), carr(d2g), carr(d2chi), carr(matter), con)
    if st.use_z:
        # with Z != 0 the Einstein constraints need not vanish; check Theta and gt^ij Z_j instead
        zexact = [float(v) for v in st.state_bssn(*x)[21:25]]
        cerr = max(abs(con[4 + c] - zexact[c]) for c in range(4)) / max(abs(v) for v in zexact)
        print(f"  {form} {name}: max |Theta, Z^i - exact| (relative) = {cerr:.2e}")
        assert cerr < TOL_CON, f"{form} {name}: Theta and Z^i do not match the exact values"
        return
    # scale of the constraints: size of K^2 and the second derivatives of the metric
    cscale = max(state[7]**2, max(abs(v) for v in d2g), abs(matter[0]))
    cerr = max(abs(c) for c in con[:ncon]) / cscale
    print(f"  {form} {name}: max |constraints| (relative) = {cerr:.2e}")
    assert cerr < TOL_CON, f"{form} {name}: constraints do not vanish for an exact solution"


def check_z4c_damping(lib, st: Spacetime, x) -> None:
    """Z4c drops some non-principal Z terms, so it is not exact for Z != 0; check
    instead that the damping terms (Hilditch et al. 2013) are as expected:
    RHS(kappa) - RHS(0) for Khat, Gt^i and Theta"""
    state, du, d2g, d2chi, d2alpha, d2beta, matter, exact = kernel_inputs(st, 'z4c', x)

    def rhs(kappa):
        r = (ctypes.c_double * 22)()
        lib.z4c_rhs_point(carr(state), carr(du), carr(d2g), carr(d2chi), carr(d2alpha), carr(d2beta),
                          carr(matter), carr(kappa), ctypes.c_double(0.0), ctypes.c_int(1),
                          ctypes.c_double(1.0), ctypes.c_double(0.0), r)
        return list(r)

    k1, k2 = KAPPA[0], KAPPA[1]
    diff = [a - b for a, b in zip(rhs((k1, k2, 0.0)), rhs((0.0, 0.0, 0.0)))]
    alpha, theta = state[17], state[21]
    gZ = [float(v) for v in st.state_bssn(*x)[22:25]]
    expect = [0.0] * 22
    expect[7] = alpha * k1 * (1 - k2) * theta
    expect[21] = -alpha * k1 * (2 + k2) * theta
    for i in range(3):
        expect[14 + i] = -4 * alpha * k1 * gZ[i]
    err = max(abs(a - b) for a, b in zip(diff, expect)) / max(abs(v) for v in expect)
    print(f"  z4c damping terms: max relative difference = {err:.2e}")
    assert err < TOL_RHS, "z4c damping terms do not match"


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        libs = compile_kernels(Path(tmp))
        print("checking BSSN, Z4c and CCZ4 kernels against exact solutions...")
        x_s = (mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("-1.1"), mp.mpf("0.8"))
        x_f = (mp.mpf("1.2"), mp.mpf("0.4"), mp.mpf("-0.7"), mp.mpf("0.9"))
        for form in NVAR:
            check(libs[form], form, "Schwarzschild", Spacetime(schwarzschild), x_s)
            check(libs[form], form, "FLRW dust", Spacetime(flrw_dust), x_f)
        check(libs['ccz4'], 'ccz4', "Schwarzschild + Z", Spacetime(schwarzschild, use_z=True), x_s)
        check(libs['ccz4'], 'ccz4', "FLRW dust + Z", Spacetime(flrw_dust, use_z=True), x_f)
        check_z4c_damping(libs['z4c'], Spacetime(schwarzschild, use_z=True), x_s)
    print("conformal exact-solution tests passed")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as exc:
        print(f"conformal exact-solution tests failed: {exc}", file=sys.stderr)
        sys.exit(1)
