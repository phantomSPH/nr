#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — emit the ADM-TT constraint-density kernel from SymPy expressions
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Generate src/generated/admtt_kernel.{c,h}.

The kernel evaluates, at one mesh point, the density

  w = N H - N^i H_i

of the gravitational part of the ADM Hamiltonian (G = c = 1),

  H   = [ -sqrt(g) R + (16 pi)^2 (g_ik g_jl - g_ij g_kl / 2) pi^ij pi^kl / sqrt(g) ] / (16 pi)
  H_i = 2 q_i - d_i g_jk pi^jk ,   q_i = d_k (g_ij pi^jk) ,

through the constraints con = (H, -H_i) = dw/d(N, N^i) and their Jacobian
with respect to every input. Since w is linear in the lapse and shift, the
Jacobian gives both the linearised constraints and, transposed, every
derivative of w. The derivatives are taken symbolically, so forces
assembled from them are exact gradients of the discrete Hamiltonian.

Layout (0-based; symmetric pairs packed as xx,xy,xz,yy,yz,zz = 0..5):
  g[6]     metric g_(ab)
  dg[18]   d_k g_(ab)        at  a + 6*k
  d2g[36]  d_k d_l g_(ab)    at  a + 6*(kl), (kl) packed
  dv[3]    q_i = d_k (g_ij pi^jk), supplied by the caller so that the
           divergence can be taken on the mesh where it should be
  pi[6]    momentum pi^(ab)
The Jacobian is jac[a + 4*q] = d con[a] / d input[q], with the 69 inputs in
the order g, dg, d2g, dv, pi. Derivatives are with respect to the stored
numbers, so an off-diagonal packed component stands for both of its
symmetric entries.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from sympy import Matrix, Rational, Symbol, ccode, cse, pi, sqrt, symbols

PACK = [[0, 1, 2], [1, 3, 4], [2, 4, 5]]
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def make_symbols():
    """Input symbols, with the inverse metric and sqrt(det) as intermediates."""
    s = {}
    s["lam"] = symbols("lam0:4", real=True)
    s["g"] = symbols("g0:6", real=True)
    s["gi"] = symbols("gi0:6", real=True)
    s["sg"] = Symbol("sg", positive=True)
    s["dg"] = [[Symbol(f"dg{a}_{k}", real=True) for k in range(3)] for a in range(6)]
    s["d2g"] = [[Symbol(f"d2g{a}_{kl}", real=True) for kl in range(6)] for a in range(6)]
    s["dv"] = symbols("dv0:3", real=True)
    s["pi"] = symbols("pi0:6", real=True)
    return s


def ricci_scalar(gi, dg, d2g):
    """Ricci scalar from the inverse metric gi(a,b) and the functions
    dg(a,b,k) = d_k g_ab, d2g(a,b,k,l) = d_k d_l g_ab."""
    r3 = range(3)

    def glow(c, a, b):          # Christoffel symbol with the first index lowered
        return Rational(1, 2)*(dg(c, b, a) + dg(c, a, b) - dg(a, b, c))

    def dglow(c, a, b, e):      # its derivative along e
        return Rational(1, 2)*(d2g(c, b, a, e) + d2g(c, a, b, e) - d2g(a, b, c, e))

    gam = [[[sum(gi(c, d)*glow(d, a, b) for d in r3) for b in r3] for a in r3] for c in r3]

    def dgam(c, a, b, e):       # d_e Gamma^c_ab
        return sum(gi(c, d)*dglow(d, a, b, e) for d in r3) \
             - sum(gi(c, m)*dg(m, n, e)*gam[n][a][b] for m in r3 for n in r3)

    total = 0
    for a in r3:
        for b in r3:
            rab = sum(dgam(c, a, b, c) - dgam(c, a, c, b) for c in r3)
            rab += sum(gam[c][c][d]*gam[d][a][b] - gam[c][b][d]*gam[d][a][c]
                       for c in r3 for d in r3)
            total += gi(a, b)*rab
    return total


def density(s):
    """The density w as a function of the input and intermediate symbols."""
    r3 = range(3)
    g = lambda a, b: s["g"][PACK[a][b]]
    gi = lambda a, b: s["gi"][PACK[a][b]]
    dg = lambda a, b, k: s["dg"][PACK[a][b]][k]
    d2g = lambda a, b, k, l: s["d2g"][PACK[a][b]][PACK[k][l]]
    p = lambda a, b: s["pi"][PACK[a][b]]
    lapse, shift, sg = s["lam"][0], s["lam"][1:], s["sg"]

    curv = ricci_scalar(gi, dg, d2g)
    pp = sum(g(a, c)*g(b, d)*p(a, b)*p(c, d) for a in r3 for b in r3 for c in r3 for d in r3)
    tr = sum(g(a, b)*p(a, b) for a in r3 for b in r3)
    ham = -sg*curv/(16*pi) + 16*pi*(pp - tr**2/2)/sg
    mom = [2*s["dv"][i] - sum(dg(j, k, i)*p(j, k) for j in r3 for k in r3) for i in r3]
    return lapse*ham - sum(shift[i]*mom[i] for i in r3)


def metric_chain(s, w):
    """Total derivative of w with respect to the packed metric, through the
    inverse metric and sqrt(det)."""
    gi = lambda a, b: s["gi"][PACK[a][b]]
    wgi = [w.diff(x) for x in s["gi"]]
    wsg = w.diff(s["sg"])
    out = []
    for c, (a, b) in enumerate(PAIRS):
        mult = 1 if a == b else 2
        dgi = [-(gi(e, a)*gi(f, b) + gi(e, b)*gi(f, a))/(2 if a == b else 1) for (e, f) in PAIRS]
        out.append(w.diff(s["g"][c]) + sum(wgi[d]*dgi[d] for d in range(6))
                   + wsg*Rational(mult, 2)*s["sg"]*gi(a, b))
    return out


def inverse_lines(s):
    """C statements for the inverse metric and sqrt(det) from g."""
    gm = Matrix(3, 3, lambda a, b: s["g"][PACK[a][b]])
    det = gm.det()
    adj = gm.adjugate()
    lines = [ccode(det, assign_to="const double det")]
    for d, (a, b) in enumerate(PAIRS):
        lines.append("const double " + ccode(adj[a, b]/Symbol("det"), assign_to=f"gi{d}"))
    lines.append("const double sg = sqrt(det);")
    return lines


def unpack_lines():
    """C statements copying the input arrays to named scalars."""
    lines = [f"const double g{i} = g[{i}];" for i in range(6)]
    lines += [f"const double dg{a}_{k} = dg[{a + 6*k}];" for k in range(3) for a in range(6)]
    lines += [f"const double d2g{a}_{kl} = d2g[{a + 6*kl}];" for kl in range(6) for a in range(6)]
    lines += [f"const double dv{i} = dv[{i}];" for i in range(3)]
    lines += [f"const double pi{i} = pi[{i}];" for i in range(6)]
    return lines


def input_derivatives(s, f):
    """Derivatives of f with respect to the 69 inputs, in storage order."""
    out = metric_chain(s, f)
    out += [f.diff(s["dg"][a][k]) for k in range(3) for a in range(6)]
    out += [f.diff(s["d2g"][a][kl]) for kl in range(6) for a in range(6)]
    out += [f.diff(x) for x in s["dv"]]
    out += [f.diff(x) for x in s["pi"]]
    return out


def cse_lines(exprs, targets):
    """C statements evaluating exprs into targets with common subexpressions."""
    repl, reduced = cse(exprs, optimizations="basic")
    lines = ["const double " + ccode(e, assign_to=str(sym)) for sym, e in repl]
    lines += [ccode(e, assign_to=t) for t, e in zip(targets, reduced)]
    return lines


NINPUT = 69
ARGS_IN = "const double *g, const double *dg, const double *d2g, const double *dv, const double *pi"
PROTO_CON = f"void admtt_constraints({ARGS_IN}, double *con)"
PROTO_JAC = f"void admtt_jacobian({ARGS_IN}, double *jac)"


def emit_function(proto, lines):
    return "\n".join([proto, "{"] + ["   " + l for l in lines] + ["}"])


def generate():
    s = make_symbols()
    w = density(s)

    # constraints (H, -H_i): the derivatives of w with respect to lapse and shift
    con = [w.diff(x) for x in s["lam"]]
    body_con = unpack_lines() + inverse_lines(s) \
             + cse_lines(con, [f"con[{i}]" for i in range(4)])

    # their Jacobian with respect to the fields
    exprs, targets = [], []
    for a in range(4):
        exprs += input_derivatives(s, con[a])
        targets += [f"jac[{a + 4*q}]" for q in range(NINPUT)]
    body_jac = unpack_lines() + inverse_lines(s) + cse_lines(exprs, targets)

    source = "\n".join([
        "/* DO NOT EDIT — generated by scripts/emit_admtt_kernel.py */",
        '#include "admtt_kernel.h"',
        "#include <math.h>",
        "",
        emit_function(PROTO_CON, body_con),
        "",
        emit_function(PROTO_JAC, body_jac),
        "",
    ])
    header = "\n".join([
        "/* DO NOT EDIT — generated by scripts/emit_admtt_kernel.py */",
        "#ifndef ADMTT_KERNEL_H",
        "#define ADMTT_KERNEL_H",
        "",
        "/* Symmetric pairs are packed as xx,xy,xz,yy,yz,zz = 0..5.",
        "   dg[a + 6*k] = d_k g_a;  d2g[a + 6*kl] = d_k d_l g_a with (kl) packed. */",
        "",
        "/* con[0] = H, con[1..3] = -H_i: the constraints */",
        PROTO_CON + ";",
        "",
        "/* jac[a + 4*q] = d con[a] / d input[q] for the 69 stored components of",
        "   g, dg, d2g, dv and pi in that order */",
        PROTO_JAC + ";",
        "",
        "#endif",
        "",
    ])
    return source, header


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    default = Path(__file__).resolve().parent.parent/"src"/"generated"
    parser.add_argument("--outdir", type=Path, default=default)
    args = parser.parse_args()
    source, header = generate()
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir/"admtt_kernel.c").write_text(source)
    (args.outdir/"admtt_kernel.h").write_text(header)
    print(f"wrote {args.outdir}/admtt_kernel.c, admtt_kernel.h")


if __name__ == "__main__":
    main()
