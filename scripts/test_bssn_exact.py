#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — test the chi-BSSN C kernel against exact solutions
#--------------------------------------------------------------------------!
"""Check the compiled chi-BSSN RHS and constraint kernels against exact solutions.

Each test spacetime is a known solution written in time-dependent, fully
three-dimensional coordinates xbar^mu = x^mu + eps phi^mu(x), so that the
lapse, shift, metric and extrinsic curvature are non-trivial in every
component. The BSSN variables and their exact derivatives are computed
with mpmath at high precision. At a point, the kernel's RHS for chi,
gtilde_ij, K, Atilde_ij and Gammatilde^i must equal their exact time
derivatives, and the Hamiltonian and momentum constraints must vanish.

  1. Schwarzschild (isotropic, M = 1): vacuum, curved, with lapse and shift
  2. FLRW dust (Einstein-de Sitter): rho, S_i and S_ij all non-zero

The kernel is compiled from src/generated/evolve_bssn_rhs.c (or
$NR_GENERATED_DIR) with $CC (default cc).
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
COMPS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
TOL_RHS = 1.0e-12   # relative to the largest exact time derivative
TOL_CON = 1.0e-12   # relative to the size of the terms in the constraints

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


def cached(f):
    """Cache f by point and working precision (mpmath.diff raises the precision)."""
    fc = lru_cache(maxsize=None)(lambda prec, *x: f(*x))
    return lambda *x: fc(mp.mp.prec, *x)


def transformed(base):
    """Metric and stress-energy in the perturbed coordinates x (cached by point)."""
    @cached
    def g4(*x):
        xb = [x[m] + EPS * WAVES[m][0](sum(k * xi for k, xi in zip(WAVES[m][2], x))) for m in range(4)]
        J = mp.matrix(4, 4)
        for m in range(4):
            arg = sum(k * xi for k, xi in zip(WAVES[m][2], x))
            for n in range(4):
                J[m, n] = (1 if m == n else 0) + EPS * WAVES[m][1](arg) * WAVES[m][2][n]
        gb, Tb = base(xb)
        return J.T * gb * J, J.T * Tb * J
    return g4


class Spacetime:
    """3+1 and BSSN variables of a 4-metric, with derivatives by mpmath."""

    def __init__(self, base):
        self.g4 = transformed(base)
        self.bssn = cached(self._bssn)
        self.conf = cached(self._conf)

    def gcomp(self, a, b):
        return lambda *x: self.g4(*x)[0][a, b]

    def adm(self, *x):
        """lapse, shift beta^i, gamma_ij and gamma^ij at x"""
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

    def _bssn(self, *x):
        """the 21 BSSN state variables at x"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        # d_mu g_ab by mpmath, mu = 0..3
        dg = [[[mp.diff(self.gcomp(a, b), x, tuple(1 if n == m else 0 for n in range(4)))
                for m in range(4)] for b in range(4)] for a in range(4)]
        dgam = lambda i, j, k: dg[i + 1][j + 1][k + 1]
        chr1 = lambda l, i, j: (dgam(l, i, j) + dgam(l, j, i) - dgam(i, j, l)) / 2
        Dbeta = lambda i, j: dg[0][j + 1][i + 1] - sum(
            sum(gi[k, l] * chr1(l, i, j) for l in range(3)) * bd[k] for k in range(3))
        Kij = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                Kij[i, j] = -(dgam(i, j, -1) - Dbeta(i, j) - Dbeta(j, i)) / (2 * alpha)
        K = sum(gi[i, j] * Kij[i, j] for i in range(3) for j in range(3))
        conf = self.conf(*x)
        chi = conf[0]
        A = [chi * (Kij[i, j] - gam[i, j] * K / 3) for (i, j) in COMPS]
        # Gammatilde^i = gt^jk Gt^i_jk from derivatives of gtilde
        gt = mp.matrix([[conf[1 + COMPS.index((min(i, j), max(i, j)))] for j in range(3)] for i in range(3)])
        gti = gt**-1
        dgt = [[mp.diff(lambda *y, c=c: self.conf(*y)[1 + c], x,
                        tuple(1 if n == k + 1 else 0 for n in range(4))) for k in range(3)] for c in range(6)]
        dgtf = lambda i, j, k: dgt[COMPS.index((min(i, j), max(i, j)))][k]
        Gam = [sum(gti[i, l] * gti[j, k] * (dgtf(l, j, k) + dgtf(l, k, j) - dgtf(j, k, l)) / 2
                   for j in range(3) for k in range(3) for l in range(3)) for i in range(3)]
        return [chi] + conf[1:] + [K] + A + Gam + [alpha] + bu

    def matter(self, *x):
        """rho, S_i, S_ij (physical, covariant) at x"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        T = self.g4(*x)[1]
        n = [1 / alpha] + [-b / alpha for b in bu]
        rho = sum(n[a] * n[b] * T[a, b] for a in range(4) for b in range(4))
        S = [-sum(n[a] * T[a, i + 1] for a in range(4)) for i in range(3)]
        return [rho] + S + [T[i + 1, j + 1] for (i, j) in COMPS]


def deriv(f, x, *dirs):
    """partial derivative of f at x along the given coordinate directions (0 = t)"""
    order = [0, 0, 0, 0]
    for d in dirs:
        order[d] += 1
    return mp.diff(f, x, tuple(order))


def kernel_inputs(st: Spacetime, x):
    """Kernel inputs (flattened, C row-major) and exact time derivatives at x."""
    var = lambda v: (lambda *y: st.bssn(*y)[v])
    state = [float(v) for v in st.bssn(*x)]
    du = [float(deriv(var(v), x, d + 1)) for v in range(21) for d in range(3)]
    gtc = lambda c: (lambda *y: st.conf(*y)[1 + c])
    d2g = [float(deriv(gtc(c), x, a + 1, b + 1)) for c in range(6) for a in range(3) for b in range(3)]
    d2chi = [float(deriv(lambda *y: st.conf(*y)[0], x, a + 1, b + 1)) for a in range(3) for b in range(3)]
    alp = lambda *y: st.adm(*y)[0]
    d2alpha = [float(deriv(alp, x, a + 1, b + 1)) for a in range(3) for b in range(3)]
    d2beta = [float(deriv(lambda *y, i=i: st.adm(*y)[1][i], x, a + 1, b + 1))
              for i in range(3) for a in range(3) for b in range(3)]
    matter = [float(m) for m in st.matter(*x)]
    exact = [float(deriv(var(v), x, 0)) for v in range(17)]
    return state, du, d2g, d2chi, d2alpha, d2beta, matter, exact


def compile_kernel(tmp: Path) -> ctypes.CDLL:
    root = Path(__file__).resolve().parents[1]
    gen = Path(os.environ.get("NR_GENERATED_DIR", root / "src" / "generated"))
    lib = tmp / "libbssn.so"
    cc = os.environ.get("CC", "cc")
    subprocess.run([cc, "-O1", "-shared", "-fPIC", f"-I{gen}", "-o", str(lib),
                    str(gen / "evolve_bssn_rhs.c")], check=True)
    return ctypes.CDLL(str(lib))


def carr(vals):
    return (ctypes.c_double * len(vals))(*vals)


def check(lib, name: str, st: Spacetime, x) -> None:
    state, du, d2g, d2chi, d2alpha, d2beta, matter, exact = kernel_inputs(st, x)
    rhs = (ctypes.c_double * 21)()
    lib.bssn_rhs_point(carr(state), carr(du), carr(d2g), carr(d2chi), carr(d2alpha), carr(d2beta),
                       carr(matter), ctypes.c_double(0.0), ctypes.c_int(1), ctypes.c_double(1.0),
                       ctypes.c_double(0.0), rhs)
    scale = max(abs(e) for e in exact)
    err = max(abs(rhs[v] - exact[v]) for v in range(17)) / scale
    print(f"  {name}: max |rhs - d_t exact| / max|d_t exact| = {err:.2e}")
    assert err < TOL_RHS, f"{name}: BSSN RHS does not match exact solution"

    ham = ctypes.c_double()
    mom = (ctypes.c_double * 3)()
    lib.bssn_constraints_point(carr(state), carr(du), carr(d2g), carr(d2chi), carr(matter),
                               ctypes.byref(ham), mom)
    # scale of the constraints: size of K^2 and the second derivatives of the metric
    cscale = max(state[7]**2, max(abs(v) for v in d2g), abs(matter[0]))
    cerr = max(abs(ham.value), *(abs(m) for m in mom)) / cscale
    print(f"  {name}: max |H|, |M^i| (relative) = {cerr:.2e}")
    assert cerr < TOL_CON, f"{name}: constraints do not vanish for an exact solution"


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        lib = compile_kernel(Path(tmp))
        print("checking chi-BSSN kernel against exact solutions...")
        x = (mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("-1.1"), mp.mpf("0.8"))
        check(lib, "Schwarzschild", Spacetime(schwarzschild), x)
        x = (mp.mpf("1.2"), mp.mpf("0.4"), mp.mpf("-0.7"), mp.mpf("0.9"))
        check(lib, "FLRW dust", Spacetime(flrw_dust), x)
    print("BSSN exact-solution tests passed")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as exc:
        print(f"BSSN exact-solution tests failed: {exc}", file=sys.stderr)
        sys.exit(1)
