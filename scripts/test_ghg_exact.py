#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — test the 3+1 GHG C kernels against exact solutions
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Check the compiled GHG RHS and constraint kernels against exact solutions.

The spacetimes are those of test_conformal_exact.py (Schwarzschild and FLRW
dust in time-dependent, three-dimensional coordinates). These coordinates are
not harmonic, so the GH constraint C^mu = H^mu + g^ab Gamma^mu_ab (with H = 0
and a flat background, Brown 2011 eq. 1) does not vanish. Any metric is
nevertheless an exact solution of the damped GH equations (Brown eq. 2a)

  E_ab = R_ab - D_(a C_b) + kappa [n_(a C_b) - g_ab n.C / 2] = 8 pi (T_ab - g_ab T/2)

with the effective source 8 pi T_ab = E_ab - g_ab E/2, and n_a = (-alpha, 0, 0, 0).
With pi and rho^i set from d_t alpha and d_t beta^i (Brown eqs. A8, H = 0), the
kernel RHS of every variable must equal its exact time derivative, which tests
all the constraint and damping terms. The constraint kernel must return the
exact C_perp = n^a C_a and C^i = g^ij C_j, and H = M_i = 0 with the true source.
"""

from __future__ import annotations

import ctypes
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import mpmath as mp

from test_conformal_exact import COMPS, Spacetime, cached, carr, deriv, flrw_dust, schwarzschild

KAPPA = 0.3
NVAR = 20
TOL_RHS = 1.0e-12   # relative to the largest exact time derivative
TOL_CON = 1.0e-12   # relative to the size of the terms in the constraints


class GHGSpacetime(Spacetime):
    """GHG variables of a 4-metric, and the effective GH source"""

    def __init__(self, base):
        super().__init__(base)
        self.ghg = cached(self._ghg)
        self.cvec = cached(self._cvec)

    def _ghg(self, *x):
        """g_ij, K_ij, alpha, beta^i, pi, rho^i at x, with H = 0"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        Kij = self.kij(*x)
        alp = lambda *y: self.adm(*y)[0]
        da = [deriv(alp, x, d) for d in range(4)]
        db = [[deriv(lambda *y, i=i: self.adm(*y)[1][i], x, d) for d in range(4)] for i in range(3)]
        # pi = d_perp alpha / alpha^2, rho_i = g_ij (d_t beta^j - beta^k d_k beta^j) / alpha^2 + d_i alpha / alpha
        pi_ = (da[0] - sum(bu[k] * da[k + 1] for k in range(3))) / alpha**2
        rd = [sum(gam[i, j] * (db[j][0] - sum(bu[k] * db[j][k + 1] for k in range(3))) for j in range(3)) / alpha**2
              + da[i + 1] / alpha for i in range(3)]
        ru = [sum(gi[i, j] * rd[j] for j in range(3)) for i in range(3)]
        return [gam[i, j] for (i, j) in COMPS] + [Kij[i, j] for (i, j) in COMPS] + [alpha] + bu + [pi_] + ru

    def _cvec(self, *x):
        """C_a = g_ab g^cd Gamma^b_cd (lowered)"""
        g = self.g4(*x)[0]
        gi = g**-1
        Gam = self.gamma4(*x)
        Cu = [sum(gi[c, d] * Gam[b][c][d] for c in range(4) for d in range(4)) for b in range(4)]
        return [sum(g[a, b] * Cu[b] for b in range(4)) for a in range(4)]

    def teff(self, *x):
        """effective source of the damped GH equations"""
        g = self.g4(*x)[0]
        gi = g**-1
        Gam = self.gamma4(*x)
        ric = self.ricci4(*x)
        C = self.cvec(*x)
        dC = [[deriv(lambda *y, b=b: self.cvec(*y)[b], x, a) for b in range(4)] for a in range(4)]
        DC = lambda a, b: dC[a][b] - sum(Gam[c][a][b] * C[c] for c in range(4))
        n = [-self.adm(*x)[0], 0, 0, 0]
        nC = sum(gi[a, b] * n[a] * C[b] for a in range(4) for b in range(4))
        E = mp.matrix(4, 4)
        for a in range(4):
            for b in range(4):
                E[a, b] = ric[a, b] - (DC(a, b) + DC(b, a)) / 2 \
                    + KAPPA * ((n[a] * C[b] + n[b] * C[a]) / 2 - g[a, b] * nC / 2)
        trE = sum(gi[a, b] * E[a, b] for a in range(4) for b in range(4))
        return (E - g * trE / 2) / (8 * mp.pi)

    def true_matter(self, *x):
        """rho, j_i, s_ij from the stress-energy of the base solution"""
        teff = self.teff
        self.teff = lambda *y: self.g4(*y)[1]
        try:
            return self.matter(*x)
        finally:
            self.teff = teff

    def exact_constraints(self, *x):
        """C_perp = n^a C_a and C^i = g^ij C_j"""
        alpha, bu, bd, gam, gi = self.adm(*x)
        C = self.cvec(*x)
        cperp = (C[0] - sum(bu[i] * C[i + 1] for i in range(3))) / alpha
        return [cperp] + [sum(gi[i, j] * C[j + 1] for j in range(3)) for i in range(3)]


def compile_kernel(tmp: Path):
    root = Path(__file__).resolve().parents[1]
    gen = Path(os.environ.get("NR_GENERATED_DIR", root / "src" / "generated"))
    lib = tmp / "libghg.so"
    subprocess.run([os.environ.get("CC", "cc"), "-O1", "-shared", "-fPIC", f"-I{gen}", "-o", str(lib),
                    str(gen / "evolve_ghg_rhs.c")], check=True)
    return ctypes.CDLL(str(lib))


def check(lib, name: str, st: GHGSpacetime, x) -> None:
    var = lambda v: (lambda *y: st.ghg(*y)[v])
    state = [float(v) for v in st.ghg(*x)]
    du = [float(deriv(var(v), x, d + 1)) for v in range(NVAR) for d in range(3)]
    gcomp = lambda c: (lambda *y: st.ghg(*y)[c])
    d2g = [float(deriv(gcomp(c), x, a + 1, b + 1)) for c in range(6) for a in range(3) for b in range(3)]
    d2alpha = [float(deriv(var(12), x, a + 1, b + 1)) for a in range(3) for b in range(3)]
    d2beta = [float(deriv(var(13 + i), x, a + 1, b + 1)) for i in range(3) for a in range(3) for b in range(3)]
    matter = [float(m) for m in st.matter(*x)]
    exact = [float(deriv(var(v), x, 0)) for v in range(NVAR)]

    # pure GH gauge (lapse code 4, harmonic shift)
    rhs = (ctypes.c_double * NVAR)()
    lib.ghg_rhs_point(carr(state), carr(du), carr(d2g), carr(d2alpha), carr(d2beta), carr(matter),
                      ctypes.c_double(KAPPA), ctypes.c_int(4), ctypes.c_double(1.0), ctypes.c_double(0.0), rhs)
    scale = max(abs(e) for e in exact)
    err = [abs(rhs[v] - exact[v]) / scale for v in range(NVAR)]
    print(f"  ghg {name}: max |rhs - d_t exact| / max|d_t exact| = {max(err):.2e}")
    assert max(err) < TOL_RHS, f"ghg {name}: RHS does not match exact solution (worst variable {err.index(max(err))})"

    # harmonic-type slicing (code 3): d_t alpha = beta^k d_k alpha - f alpha^2 K
    f = 0.37
    lib.ghg_rhs_point(carr(state), carr(du), carr(d2g), carr(d2alpha), carr(d2beta), carr(matter),
                      ctypes.c_double(KAPPA), ctypes.c_int(3), ctypes.c_double(f), ctypes.c_double(0.0), rhs)
    g = mp.matrix([[state[COMPS.index((min(i, j), max(i, j)))] for j in range(3)] for i in range(3)])**-1
    trk = sum(float(g[i, j]) * state[6 + COMPS.index((min(i, j), max(i, j)))] for i in range(3) for j in range(3))
    alpha = state[12]
    expect = sum(state[13 + k] * du[3 * 12 + k] for k in range(3)) - f * alpha**2 * trk
    lerr = abs(rhs[12] - expect) / abs(expect)
    print(f"  ghg {name}: harmonic-type lapse |rhs - expected| (relative) = {lerr:.2e}")
    assert lerr < TOL_RHS, f"ghg {name}: harmonic-type lapse equation is wrong"

    # H and M_i vanish with the true source; C_perp and C^i take their exact values
    con = (ctypes.c_double * 8)()
    lib.ghg_constraints_point(carr(state), carr(du), carr(d2g), carr([float(m) for m in st.true_matter(*x)]), con)
    cscale = max(max(abs(v) for v in state[6:12])**2, max(abs(v) for v in d2g), abs(matter[0]))
    cerr = max(abs(c) for c in con[:4]) / cscale
    cexact = [float(v) for v in st.exact_constraints(*x)]
    gerr = max(abs(con[4 + c] - cexact[c]) for c in range(4)) / max(abs(v) for v in cexact)
    print(f"  ghg {name}: max |H, M_i| (relative) = {cerr:.2e}, |C_perp, C^i - exact| (relative) = {gerr:.2e}")
    assert cerr < TOL_CON, f"ghg {name}: H, M_i do not vanish for an exact solution"
    assert gerr < TOL_CON, f"ghg {name}: C_perp, C^i do not match the exact values"


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        lib = compile_kernel(Path(tmp))
        print("checking the GHG kernel against exact solutions...")
        check(lib, "Schwarzschild", GHGSpacetime(schwarzschild),
              (mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("-1.1"), mp.mpf("0.8")))
        check(lib, "FLRW dust", GHGSpacetime(flrw_dust),
              (mp.mpf("1.2"), mp.mpf("0.4"), mp.mpf("-0.7"), mp.mpf("0.9")))
    print("GHG exact-solution tests passed")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as exc:
        print(f"GHG exact-solution tests failed: {exc}", file=sys.stderr)
        sys.exit(1)
