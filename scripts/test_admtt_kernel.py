#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — checks of the expressions behind the ADM-TT constraint kernel
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Verify the constraint density of emit_admtt_kernel.py on exact solutions.

1. The Ricci scalar agrees with a direct evaluation for a generic metric.
2. Schwarzschild in Kerr-Schild coordinates, which has curvature, extrinsic
   curvature and shift all non-zero, satisfies both constraints.
3. A conformally flat metric with Bowen-York momentum satisfies the momentum
   constraint for any conformal factor.
"""

import sys

from mpmath import mp
from sympy import Matrix, N, Rational, diff, eye, exp, lambdify, pi, sin, sqrt, symbols, sympify

from emit_admtt_kernel import PACK, PAIRS, density, make_symbols, ricci_scalar

X = symbols("x y z", real=True)
POINT = {X[0]: 0.7, X[1]: -1.1, X[2]: 1.6}
r3 = range(3)


def num(expr):
    """Numerical value of an expression of the coordinates at POINT."""
    return float(N(sympify(expr).subs(POINT)))


def direct_ricci_scalar(g):
    """Ricci scalar at POINT of the explicit metric g(x), by differentiating
    its Christoffel symbols numerically at high precision (a route
    independent of the kernel's)."""
    mp.dps = 40
    gfun = lambdify(X, g, "mpmath")
    dgfun = [lambdify(X, g.diff(x), "mpmath") for x in X]

    def christoffel(*pos):
        gi = gfun(*pos)**-1
        dg = [f(*pos) for f in dgfun]
        return [[[sum(gi[c, d]*(dg[b][d, a] + dg[a][d, b] - dg[d][a, b]) for d in r3)/2
                  for b in r3] for a in r3] for c in r3]

    pos = [mp.mpf(POINT[x]) for x in X]
    gam = christoffel(*pos)
    gi = gfun(*pos)**-1

    def dgam(c, a, b, e):       # d_e Gamma^c_ab
        order = tuple(int(i == e) for i in r3)
        return mp.diff(lambda *q: christoffel(*q)[c][a][b], pos, order)

    total = 0
    for a in r3:
        for b in r3:
            rab = sum(dgam(c, a, b, c) - dgam(c, a, c, b) for c in r3)
            rab += sum(gam[c][c][d]*gam[d][a][b] - gam[c][b][d]*gam[d][a][c]
                       for c in r3 for d in r3)
            total += gi[a, b]*rab
    return float(total)


def substitutions(s, g, mom, divmom):
    """Numerical values at POINT of the kernel inputs for explicit fields
    g(x), pi^ij(x)."""
    gn = Matrix(3, 3, lambda a, b: num(g[a, b]))
    gi = gn.inv()
    sub = {s["sg"]: float(sqrt(gn.det()))}
    for c, (a, b) in enumerate(PAIRS):
        sub[s["g"][c]] = gn[a, b]
        sub[s["gi"][c]] = gi[a, b]
        sub[s["pi"][c]] = num(mom[a, b])
        for k in r3:
            sub[s["dg"][c][k]] = num(diff(g[a, b], X[k]))
        for kl, (k, l) in enumerate(PAIRS):
            sub[s["d2g"][c][kl]] = num(diff(g[a, b], X[k], X[l]))
    for j in r3:
        sub[s["dv"][j]] = num(divmom[j])
    return sub


def constraints(g, mom):
    """Numerical value at POINT of (H, -H_i) for explicit g and pi^ij."""
    s = make_symbols()
    w = density(s)
    gmom = g*mom
    divmom = [sum(diff(gmom[j, k], X[k]) for k in r3) for j in r3]      # d_k (g_jl pi^lk)
    sub = substitutions(s, g, mom, divmom)
    return [float(N(w.diff(lam).subs(sub))) for lam in s["lam"]]


def momentum_from_k(g, gi, kdn):
    """pi^ij = -sqrt(g) (K^ij - g^ij K)/(16 pi) for inverse metric gi"""
    kup = gi*kdn*gi
    return -sqrt(g.det())*(kup - gi*(gi*kdn).trace())/(16*pi)


def test_ricci():
    def comp(a, b):
        a, b = int(a), int(b)
        diag = (1 + Rational(1, 5)*sin(X[0] + 2*X[1])*exp(-X[2]**2/7)) if a == b else 0
        return diag + Rational(1, 10)*(X[a]*X[b] + (a + b + 1)*sin(X[0]*X[2] - X[1]))/(4 + X[0]**2)
    g = Matrix(3, 3, comp)
    s = make_symbols()
    sub = substitutions(s, g, Matrix.zeros(3, 3), [0, 0, 0])
    ours = ricci_scalar(lambda a, b: s["gi"][PACK[a][b]],
                        lambda a, b, k: s["dg"][PACK[a][b]][k],
                        lambda a, b, k, l: s["d2g"][PACK[a][b]][PACK[k][l]])
    a = float(N(ours.subs(sub)))
    b = direct_ricci_scalar(g)
    return abs(a - b)/abs(b)


def test_kerr_schild():
    mass = Rational(3, 2)
    r = sqrt(sum(x**2 for x in X))
    hh = mass/r
    l = Matrix([x/r for x in X])
    g = eye(3) + 2*hh*l*l.T
    alpha = 1/sqrt(1 + 2*hh)
    beta_dn = 2*hh*l
    gi = eye(3) - 2*hh*l*l.T/(1 + 2*hh)     # inverse metric
    gam = [[[sum(gi[c, d]*(diff(g[d, a], X[b]) + diff(g[d, b], X[a]) - diff(g[a, b], X[d]))
                 for d in r3)/2 for b in r3] for a in r3] for c in r3]
    cov = Matrix(3, 3, lambda i, j: diff(beta_dn[j], X[i]) - sum(gam[c][i][j]*beta_dn[c] for c in r3))
    kdn = (cov + cov.T)/(2*alpha)     # static slice: K_ij = D_(i beta_j) / alpha
    con = constraints(g, momentum_from_k(g, gi, kdn))
    scale = num(kdn[0, 0]**2/(16*pi))
    return max(abs(c) for c in con)/scale


def test_bowen_york():
    r = sqrt(sum(x**2 for x in X))
    n = Matrix([x/r for x in X])
    p = Matrix([Rational(1, 3), -Rational(1, 2), Rational(1, 4)])
    pn = (p.T*n)[0]
    abar = Rational(3, 2)/r**2*(p*n.T + n*p.T - (eye(3) - n*n.T)*pn)
    psi = 1 + Rational(4, 5)/r + Rational(1, 10)*sin(X[0])
    g = psi**4*eye(3)
    mom = abar/psi**4          # mixed components pi^i_j divergence-free and flat
    con = constraints(g, mom)
    scale = num(abar[0, 1]/r)
    return max(abs(c) for c in con[1:])/abs(scale)


def main():
    tests = [("Ricci scalar", test_ricci), ("Kerr-Schild constraints", test_kerr_schild),
             ("Bowen-York momentum constraint", test_bowen_york)]
    nfail = 0
    for name, func in tests:
        err = func()
        ok = err < 1e-10
        nfail += not ok
        print(f" admtt kernel: {name}: error {err:.1e} {'PASSED' if ok else 'FAILED'}")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
