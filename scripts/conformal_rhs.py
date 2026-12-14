#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — SymPy equations and C code generation for the conformal
# (BSSN-family) formulations: chi-BSSN, Z4c and CCZ4
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
#--------------------------------------------------------------------------!
"""Equations of motion for the conformal 3+1 formulations, as SymPy expressions.

Shared variables (chi = det(gamma)^(-1/3), gt_ij = chi gamma_ij):

  0 chi, 1-6 gt_ij, 7 K (BSSN, CCZ4) or Khat = K - 2 Theta (Z4c), 8-13 At_ij,
  14-16 Gt^i (BSSN, Z4c) or Ghat^i = Gt^i_d + 2 gt^ij Z_j (CCZ4), 17 alpha,
  18-20 beta^i, and for Z4c and CCZ4 21 Theta.

References:
  BSSN : Alcubierre (2008), "Introduction to 3+1 Numerical Relativity";
         Bruegmann et al. (2008) PRD 77, 024027
  Z4c  : Bernuzzi & Hilditch (2010) PRD 81, 084003;
         Hilditch et al. (2013) PRD 88, 084057, eqs. (1)-(10)
  CCZ4 : Alic et al. (2012) PRD 85, 064040, eqs. (14)-(19), (23)

Matter sources are rho = n^a n^b T_ab, S_i = -n^a T_ai and S_ij = T_ij
(physical, covariant), packed as matter[10] = (rho, S_x, S_y, S_z,
S_xx, S_xy, S_xz, S_yy, S_yz, S_zz). Damping coefficients are passed as
kappa[3] = (kappa1, kappa2, kappa3); kappa3 = 1 makes CCZ4 fully covariant.
"""

from __future__ import annotations

from sympy import Matrix, Rational, Symbol, ccode, cse, pi

# symmetric 3x3 storage order used throughout (xx, xy, xz, yy, yz, zz)
COMPS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
# state layout (0-based, must match the Fortran *_layout.f90 minus one)
S_CHI, S_G, S_K, S_A, S_GAM, S_ALPHA, S_BETA, S_THETA = 0, 1, 7, 8, 14, 17, 18, 21
NVAR = {'bssn': 21, 'z4c': 22, 'ccz4': 22}


def comp(i: int, j: int) -> int:
    """Index of (i,j) in the 6-component symmetric storage."""
    return COMPS.index((min(i, j), max(i, j)))


def sym2(name: str, i: int, j: int) -> Symbol:
    """Symbol for a symmetric second derivative (only i <= j is stored/read)."""
    return Symbol(f"{name}[{min(i, j)}][{max(i, j)}]", real=True)


class Inputs:
    """Symbols for the kernel inputs, named as the C expressions they stand for."""

    def __init__(self, nvar: int):
        self.st = [Symbol(f"state[{v}]", real=True) for v in range(nvar)]
        self.du = [[Symbol(f"du[{v}][{d}]", real=True) for d in range(3)] for v in range(nvar)]
        self.d2g = [[[Symbol(f"d2g[{c}][{min(a, b)}][{max(a, b)}]", real=True) for b in range(3)]
                     for a in range(3)] for c in range(6)]
        self.d2chi = [[sym2("d2chi", a, b) for b in range(3)] for a in range(3)]
        self.d2alpha = [[sym2("d2alpha", a, b) for b in range(3)] for a in range(3)]
        self.d2beta = [[[Symbol(f"d2beta[{i}][{min(a, b)}][{max(a, b)}]", real=True) for b in range(3)]
                        for a in range(3)] for i in range(3)]
        self.matter = [Symbol(f"matter[{m}]", real=True) for m in range(10)]
        self.kappa = [Symbol(f"kappa[{m}]", real=True) for m in range(3)]
        # inverse conformal metric, computed in a first stage of the kernel
        self.gi = Matrix(3, 3, lambda i, j: Symbol(f"gi[{comp(i, j)}]", real=True))


class Geometry:
    """Conformal metric quantities shared by the formulations. With s_chi = None
    the metric stored from s_g is the physical one (chi = 1), as for GHG."""

    def __init__(self, x: Inputs, s_g: int = S_G, s_alpha: int = S_ALPHA, s_chi: int | None = S_CHI):
        st, du, gi = x.st, x.du, x.gi
        if s_chi is None:
            self.chi, self.dchi, self.d2chi = 1, [0, 0, 0], [[0] * 3 for _ in range(3)]
        else:
            self.chi = st[s_chi]
            self.dchi = [du[s_chi][k] for k in range(3)]
            self.d2chi = x.d2chi
        self.g = Matrix(3, 3, lambda i, j: st[s_g + comp(i, j)])
        self.dg = lambda i, j, k: du[s_g + comp(i, j)][k]
        self.dalpha = [du[s_alpha][k] for k in range(3)]
        self.gi = gi
        # Christoffels of the first kind Gl[l][i][j] = Gt_lij and second kind Gu[k][i][j] = Gt^k_ij
        self.Gl = [[[Rational(1, 2) * (self.dg(j, l, i) + self.dg(i, l, j) - self.dg(i, j, l))
                     for j in range(3)] for i in range(3)] for l in range(3)]
        self.Gu = [[[sum(gi[k, l] * self.Gl[l][i][j] for l in range(3)) for j in range(3)]
                    for i in range(3)] for k in range(3)]
        # contracted Christoffels from the metric, Gt^k_d = gt^ij Gt^k_ij
        self.Gd = [sum(gi[i, j] * self.Gu[k][i][j] for i in range(3) for j in range(3)) for k in range(3)]
        # d_k gt^ij = -gt^ia gt^jb d_k gt_ab
        self.dgi = lambda i, j, k: -sum(gi[i, a] * gi[j, b] * self.dg(a, b, k)
                                        for a in range(3) for b in range(3))

    def dGd(self, x: Inputs):
        """d_j Gt^k_d, from the second derivatives of the conformal metric."""
        gi, d2g = self.gi, x.d2g
        dGl = lambda l, a, b, j: Rational(1, 2) * (d2g[comp(b, l)][a][j] + d2g[comp(a, l)][b][j]
                                                    - d2g[comp(a, b)][l][j])
        return [[sum(self.dgi(a, b, j) * self.Gu[k][a][b]
                     + gi[a, b] * sum(self.dgi(k, l, j) * self.Gl[l][a][b] + gi[k, l] * dGl(l, a, b, j)
                                      for l in range(3))
                     for a in range(3) for b in range(3)) for j in range(3)] for k in range(3)]

    def ricci(self, x: Inputs, gam, dgam):
        """Physical Ricci tensor R_ij = Rt_ij + Rchi_ij, with the given contracted
        Christoffels gam^k (and derivatives dgam[k][j]) in the derivative term"""
        gi, g, chi, dchi, Gl, Gu, Gd = self.gi, self.g, self.chi, self.dchi, self.Gl, self.Gu, self.Gd
        hchi = Matrix(3, 3, lambda i, j: self.d2chi[i][j] - sum(Gu[k][i][j] * dchi[k] for k in range(3)))
        lap_chi = sum(gi[i, j] * hchi[i, j] for i in range(3) for j in range(3))
        dchi2 = sum(gi[i, j] * dchi[i] * dchi[j] for i in range(3) for j in range(3))
        R = Matrix.zeros(3, 3)
        for i in range(3):
            for j in range(i, 3):
                rt = -Rational(1, 2) * sum(gi[l, m] * x.d2g[comp(i, j)][l][m] for l in range(3) for m in range(3))
                rt += Rational(1, 2) * sum(g[k, i] * dgam[k][j] + g[k, j] * dgam[k][i] for k in range(3))
                rt += sum(Gd[k] * Rational(1, 2) * (Gl[i][j][k] + Gl[j][i][k]) for k in range(3))
                rt += sum(gi[l, m] * (Gu[k][l][i] * Gl[j][k][m] + Gu[k][l][j] * Gl[i][k][m]
                                      + Gu[k][i][m] * Gl[k][l][j])
                          for k in range(3) for l in range(3) for m in range(3))
                rchi = (hchi[i, j] + g[i, j] * lap_chi) / (2 * chi) \
                    - (dchi[i] * dchi[j] + 3 * g[i, j] * dchi2) / (4 * chi**2)
                R[i, j] = rt + rchi
                R[j, i] = R[i, j]
        return R

    def ddalpha(self, x: Inputs):
        """Physical covariant Hessian D_i D_j alpha"""
        gi, g, chi, dchi, dalpha = self.gi, self.g, self.chi, self.dchi, self.dalpha
        dchi_dalpha = sum(gi[k, l] * dchi[k] * dalpha[l] for k in range(3) for l in range(3))
        return Matrix(3, 3, lambda i, j: x.d2alpha[i][j] - sum(self.Gu[k][i][j] * dalpha[k] for k in range(3))
                      + (dchi[i] * dalpha[j] + dchi[j] * dalpha[i] - g[i, j] * dchi_dalpha) / (2 * chi))

    def phys_christoffel(self):
        """Physical Christoffels Gamma^k_ij of gamma_ij = gt_ij / chi"""
        gi, g, chi, dchi = self.gi, self.g, self.chi, self.dchi
        d = lambda a, b: 1 if a == b else 0
        return [[[self.Gu[k][i][j] - (d(k, i) * dchi[j] + d(k, j) * dchi[i]
                                      - g[i, j] * sum(gi[k, l] * dchi[l] for l in range(3))) / (2 * chi)
                  for j in range(3)] for i in range(3)] for k in range(3)]

    def trace(self, M):
        """Physical trace gamma^ij M_ij = chi gt^ij M_ij"""
        return self.chi * sum(self.gi[i, j] * M[i, j] for i in range(3) for j in range(3))

    def raise2(self, M):
        """Raise both indices of a symmetric tensor with gt^ij."""
        gi = self.gi
        return Matrix(3, 3, lambda i, j: sum(gi[i, a] * gi[j, b] * M[a, b] for a in range(3) for b in range(3)))


def tracefree_conformal(geo: Geometry, X):
    """X_ij - (1/3) gt_ij gt^kl X_kl (the trace-free part, which is conformally invariant)"""
    trX = sum(geo.gi[k, l] * X[k, l] for k in range(3) for l in range(3))
    return Matrix(3, 3, lambda i, j: X[i, j] - geo.g[i, j] * trX / 3)


def lie_shift_terms(x: Inputs, M, v0):
    """beta^k d_k M_ij + M_ik d_j beta^k + M_jk d_i beta^k - (2/3) M_ij d_k beta^k for
    a weight -2/3 symmetric tensor stored from state index v0"""
    beta = [x.st[S_BETA + i] for i in range(3)]
    dbeta = [[x.du[S_BETA + i][k] for k in range(3)] for i in range(3)]
    divb = sum(dbeta[k][k] for k in range(3))
    return Matrix(3, 3, lambda i, j: sum(beta[k] * x.du[v0 + comp(i, j)][k] for k in range(3))
                  + sum(M[i, k] * dbeta[k][j] + M[j, k] * dbeta[k][i] for k in range(3))
                  - Rational(2, 3) * M[i, j] * divb)


def rhs_exprs(form: str, x: Inputs):
    """RHS of chi, gt_ij, K (or Khat), At_ij, Gt^i (or Ghat^i) and, for Z4c and CCZ4, Theta."""
    st, du = x.st, x.du
    geo = Geometry(x)
    gi, g, chi, dchi, dalpha = geo.gi, geo.g, geo.chi, geo.dchi, geo.dalpha
    alpha = st[S_ALPHA]
    beta = [st[S_BETA + i] for i in range(3)]
    dbeta = [[du[S_BETA + i][k] for k in range(3)] for i in range(3)]
    divb = sum(dbeta[k][k] for k in range(3))
    A = Matrix(3, 3, lambda i, j: st[S_A + comp(i, j)])
    gam_ev = [st[S_GAM + i] for i in range(3)]
    dgam_ev = [[du[S_GAM + i][k] for k in range(3)] for i in range(3)]
    rho, Sd = x.matter[0], x.matter[1:4]
    Sij = Matrix(3, 3, lambda i, j: x.matter[4 + comp(i, j)])
    k1, k2, k3 = x.kappa
    theta = st[S_THETA] if form != 'bssn' else 0
    dtheta = [du[S_THETA][k] for k in range(3)] if form != 'bssn' else [0, 0, 0]
    advect = lambda v: sum(beta[k] * du[v][k] for k in range(3))

    # trace of the extrinsic curvature, K = Khat + 2 Theta for Z4c
    if form == 'z4c':
        K = st[S_K] + 2 * theta
    else:
        K = st[S_K]
    dK_ev = [du[S_K][k] for k in range(3)]

    Aup = geo.raise2(A)
    Amix = gi * A                     # Amix[k, j] = At^k_j
    AA = sum(A[i, j] * Aup[i, j] for i in range(3) for j in range(3))
    Strace = geo.trace(Sij)
    DDa = geo.ddalpha(x)
    lapl_alpha = geo.trace(DDa)

    if form == 'ccz4':
        # true Ricci tensor plus 2 D_(i Z_j), with Z_i = (1/2) gt_ij (Ghat^j - Gt^j_d)
        dGd = geo.dGd(x)
        R = geo.ricci(x, geo.Gd, dGd)
        Zd = [Rational(1, 2) * sum(g[i, j] * (gam_ev[j] - geo.Gd[j]) for j in range(3)) for i in range(3)]
        dZ = [[Rational(1, 2) * sum(geo.dg(i, j, k) * (gam_ev[j] - geo.Gd[j])
                                    + g[i, j] * (dgam_ev[j][k] - dGd[j][k]) for j in range(3))
               for k in range(3)] for i in range(3)]          # dZ[i][k] = d_k Z_i
        Gp = geo.phys_christoffel()
        DZ = Matrix(3, 3, lambda i, j: dZ[j][i] - sum(Gp[k][i][j] * Zd[k] for k in range(3)))  # D_i Z_j
        RZ = R + DZ + DZ.T
        RZtrace = geo.trace(RZ)
        Zup_phys = [chi * sum(gi[i, j] * Zd[j] for j in range(3)) for i in range(3)]
    else:
        R = geo.ricci(x, gam_ev, dgam_ev)
        RZ = R
        RZtrace = geo.trace(R)

    out = []
    # chi
    out.append(advect(S_CHI) + Rational(2, 3) * chi * (alpha * K - divb))
    # gt_ij
    lie_g = lie_shift_terms(x, g, S_G)
    for (i, j) in COMPS:
        out.append(lie_g[i, j] - 2 * alpha * A[i, j])
    # K, or Khat for Z4c
    if form == 'bssn':
        out.append(advect(S_K) - lapl_alpha + alpha * (AA + K**2 / 3) + 4 * pi * alpha * (rho + Strace))
    elif form == 'z4c':
        out.append(advect(S_K) - lapl_alpha + alpha * (AA + K**2 / 3) + 4 * pi * alpha * (rho + Strace)
                   + alpha * k1 * (1 - k2) * theta)
    else:
        out.append(advect(S_K) - lapl_alpha + alpha * (RZtrace + K**2 - 2 * theta * K)
                   - 3 * alpha * k1 * (1 + k2) * theta + 4 * pi * alpha * (Strace - 3 * rho))
    # At_ij
    Xtf = tracefree_conformal(geo, -DDa + alpha * (RZ - 8 * pi * Sij))
    lie_A = lie_shift_terms(x, A, S_A)
    for (i, j) in COMPS:
        out.append(lie_A[i, j] + chi * Xtf[i, j]
                   + alpha * ((K - 2 * theta) * A[i, j] - 2 * sum(A[i, k] * Amix[k, j] for k in range(3))))
    # Gt^i (BSSN, Z4c) or Ghat^i (CCZ4)
    for i in range(3):
        rhs = advect(S_GAM + i)
        rhs += sum(gi[j, k] * x.d2beta[i][j][k] for j in range(3) for k in range(3))
        rhs += Rational(1, 3) * sum(gi[i, j] * x.d2beta[k][j][k] for j in range(3) for k in range(3))
        rhs += -2 * sum(Aup[i, j] * dalpha[j] for j in range(3))
        rhs += 2 * alpha * (sum(geo.Gu[i][j][k] * Aup[j, k] for j in range(3) for k in range(3))
                            - Rational(3, 2) * sum(Aup[i, j] * dchi[j] for j in range(3)) / chi)
        rhs += -16 * pi * alpha * sum(gi[i, j] * Sd[j] for j in range(3))
        if form == 'bssn':
            rhs += -sum(gam_ev[k] * dbeta[i][k] for k in range(3)) + Rational(2, 3) * gam_ev[i] * divb
            rhs += -Rational(4, 3) * alpha * sum(gi[i, j] * dK_ev[j] for j in range(3))
        elif form == 'z4c':
            rhs += -sum(geo.Gd[k] * dbeta[i][k] for k in range(3)) + Rational(2, 3) * geo.Gd[i] * divb
            rhs += -Rational(2, 3) * alpha * sum(gi[i, j] * (2 * dK_ev[j] + dtheta[j]) for j in range(3))
            rhs += -2 * alpha * k1 * (gam_ev[i] - geo.Gd[i])
        else:
            Zup = [sum(gi[i, j] * Zd[j] for j in range(3)) for i in range(3)]   # gt^ij Z_j
            rhs += -sum(geo.Gd[k] * dbeta[i][k] for k in range(3)) + Rational(2, 3) * geo.Gd[i] * divb
            rhs += -Rational(4, 3) * alpha * sum(gi[i, j] * dK_ev[j] for j in range(3))
            rhs += 2 * sum(gi[k, i] * (alpha * dtheta[k] - theta * dalpha[k]
                                       - Rational(2, 3) * alpha * K * Zd[k]) for k in range(3))
            rhs += 2 * k3 * (Rational(2, 3) * Zup[i] * divb - sum(Zup[j] * dbeta[i][j] for j in range(3)))
            rhs += -2 * alpha * k1 * Zup[i]
        out.append(rhs)
    # Theta
    if form == 'z4c':
        out.append(advect(S_THETA) + alpha / 2 * (RZtrace - AA + Rational(2, 3) * K**2)
                   - alpha * (8 * pi * rho + k1 * (2 + k2) * theta))
    elif form == 'ccz4':
        out.append(advect(S_THETA) + alpha / 2 * (RZtrace - AA + Rational(2, 3) * K**2 - 2 * theta * K)
                   - sum(Zup_phys[i] * dalpha[i] for i in range(3))
                   - alpha * k1 * (2 + k2) * theta - 8 * pi * alpha * rho)
    return out


def constraint_exprs(form: str, x: Inputs):
    """Hamiltonian constraint H and momentum constraint M^i (BSSN form). For Z4c
    and CCZ4 also Theta and Z^i = gt^ij Z_j, with the true Ricci tensor in H"""
    st, du = x.st, x.du
    geo = Geometry(x)
    gi, chi, dchi = geo.gi, geo.chi, geo.dchi
    A = Matrix(3, 3, lambda i, j: st[S_A + comp(i, j)])
    dA = lambda i, j, k: du[S_A + comp(i, j)][k]
    rho, Sd = x.matter[0], x.matter[1:4]
    gam_ev = [st[S_GAM + i] for i in range(3)]
    if form == 'z4c':
        theta = st[S_THETA]
        K = st[S_K] + 2 * theta
        dK = [du[S_K][k] + 2 * du[S_THETA][k] for k in range(3)]
    else:
        K = st[S_K]
        dK = [du[S_K][k] for k in range(3)]

    if form == 'bssn':
        R = geo.ricci(x, gam_ev, [[du[S_GAM + i][k] for k in range(3)] for i in range(3)])
    else:
        R = geo.ricci(x, geo.Gd, geo.dGd(x))
    Aup = geo.raise2(A)
    AA = sum(A[i, j] * Aup[i, j] for i in range(3) for j in range(3))
    ham = geo.trace(R) + Rational(2, 3) * K**2 - AA - 16 * pi * rho

    mom = []
    for i in range(3):
        # Dt_j At^ij with At^ij = gt^ia gt^jb At_ab
        div = 0
        for j in range(3):
            for a in range(3):
                for b in range(3):
                    div += (geo.dgi(i, a, j) * gi[j, b] + gi[i, a] * geo.dgi(j, b, j)) * A[a, b] \
                        + gi[i, a] * gi[j, b] * dA(a, b, j)
        div += sum(geo.Gu[i][j][k] * Aup[j, k] + geo.Gu[j][j][k] * Aup[i, k] for j in range(3) for k in range(3))
        m = div - Rational(2, 3) * sum(gi[i, j] * dK[j] for j in range(3)) \
            - Rational(3, 2) * sum(Aup[i, j] * dchi[j] for j in range(3)) / chi \
            - 8 * pi * sum(gi[i, j] * Sd[j] for j in range(3))
        mom.append(m)
    out = [ham] + mom
    if form != 'bssn':
        out.append(st[S_THETA])
        out += [Rational(1, 2) * (gam_ev[i] - geo.Gd[i]) for i in range(3)]
    return out


def inverse_exprs(x: Inputs, s_g: int = S_G):
    """Inverse (conformal) metric gi (6 components) from the state."""
    g = Matrix(3, 3, lambda i, j: x.st[s_g + comp(i, j)])
    det = g.det()
    adj = g.adjugate()
    return [adj[i, j] / det for (i, j) in COMPS]


def emit_block(names, exprs, indent="    ") -> str:
    """C assignments for names = exprs with common subexpressions factored out."""
    reps, reduced = cse(exprs, symbols=(Symbol(f"x{n}") for n in range(1000000)), optimizations="basic")
    lines = [f"{indent}const double {ccode(s)} = {ccode(e)};" for s, e in reps]
    lines += [f"{indent}{n} = {ccode(e)};" for n, e in zip(names, reduced)]
    return "\n".join(lines)


def signatures(form: str) -> tuple[str, str]:
    """C prototypes of the RHS and constraint kernels for a formulation"""
    n = f"{form.upper()}_NVAR"
    pad = " " * (len(form) + 15)
    rhs = (f"void {form}_rhs_point(const double state[{n}],\n"
           f"{pad}const double du[{n}][3],\n"
           f"{pad}const double d2g[6][3][3],\n"
           f"{pad}const double d2chi[3][3],\n"
           f"{pad}const double d2alpha[3][3],\n"
           f"{pad}const double d2beta[3][3][3],\n"
           f"{pad}const double matter[10],\n"
           f"{pad}const double kappa[3],\n"
           f"{pad}double eta_shift,\n"
           f"{pad}int lapse_gauge,\n"
           f"{pad}double harmonic_f,\n"
           f"{pad}double prescribed_dalpha_dt,\n"
           f"{pad}double rhs[{n}])")
    pad = " " * (len(form) + 23)
    con = (f"void {form}_constraints_point(const double state[{n}],\n"
           f"{pad}const double du[{n}][3],\n"
           f"{pad}const double d2g[6][3][3],\n"
           f"{pad}const double d2chi[3][3],\n"
           f"{pad}const double matter[10],\n"
           f"{pad}double constraints[{ncon(form)}])")
    return rhs, con


def ncon(form: str) -> int:
    """number of constraint outputs: H, M^i and for Z4c/CCZ4 also Theta, Z^i"""
    return 4 if form == 'bssn' else 8


def header(form: str, banner: str) -> str:
    rhs, con = signatures(form)
    guard = f"EVOLVE_{form.upper()}_RHS_H"
    names = {'bssn': 'chi-BSSN', 'z4c': 'Z4c', 'ccz4': 'CCZ4'}[form]
    kvar = "Khat = K - 2 Theta" if form == 'z4c' else "K"
    gvar = "Ghat^i" if form == 'ccz4' else "Gt^i"
    extra = ", Theta" if form != 'bssn' else ""
    return f"""{banner}
/* NR code — {names} pointwise RHS and constraints */
/*--------------------------------------------------------------------------*/
#ifndef {guard}
#define {guard}
#ifdef __cplusplus
extern "C" {{
#endif
#define {form.upper()}_NVAR {NVAR[form]}
/* state: chi, gxx..gzz, {kvar}, Axx..Azz, {gvar}, alpha, betax..betaz{extra} */
/* du[var][dir], dir = 0,1,2 for x,y,z */
/* d2g[6][dir1][dir2], d2chi, d2alpha, d2beta[i][dir1][dir2]: second
   derivatives (only dir1 <= dir2 is read) */
/* matter[10] = rho, S_x, S_y, S_z, S_xx, S_xy, S_xz, S_yy, S_yz, S_zz
   (physical, covariant; all zero in vacuum) */
/* kappa[3] = kappa1, kappa2, kappa3 constraint damping (unused for BSSN) */
/* lapse_gauge: 0 = 1+log, 1 = frozen, 2 = prescribed d_t alpha,
   3 = harmonic-type d_t alpha = -harmonic_f alpha^2 (K - 2 Theta), plus advection */
{rhs};
/* constraints: H, M^i (BSSN form){', Theta, Z^i = gt^ij Z_j' if form != 'bssn' else ''} */
{con};
#ifdef __cplusplus
}}
#endif
#endif
"""


def source(form: str, banner: str, generator: str) -> str:
    x = Inputs(NVAR[form])
    nev = NVAR[form] - 4 if form == 'bssn' else 18
    inv = emit_block([f"gi[{c}]" for c in range(6)], inverse_exprs(x))
    out = rhs_exprs(form, x)
    names = [f"rhs[{v}]" for v in range(17)] + ([f"rhs[{S_THETA}]"] if form != 'bssn' else [])
    assert len(out) == len(names) == nev
    rhs = emit_block(names, out)
    con = emit_block([f"constraints[{c}]" for c in range(ncon(form))], constraint_exprs(form, x))
    rhs_sig, con_sig = signatures(form)
    # trace of the extrinsic curvature used by the slicing: K - 2 Theta
    klapse = "state[7]" if form != 'ccz4' else "(state[7] - 2.0 * state[21])"
    return f"""{banner}
/* NR code — pointwise RHS and constraints (see {generator}) */
/*--------------------------------------------------------------------------*/
#include <math.h>
#include "evolve_{form}_rhs.h"

#define pi 3.14159265358979323846

/* inverse of the conformal metric gtilde_ij from the state */
static void {form}_inverse_metric(const double state[{form.upper()}_NVAR], double gi[6])
{{
{inv}
}}

{rhs_sig}
{{
    double gi[6];
    int k;

    {form}_inverse_metric(state, gi);
{rhs}

    /* lapse: advection plus 1+log or harmonic-type slicing, frozen, or a prescribed rate */
    rhs[17] = 0.0;
    for (k = 0; k < 3; k++) rhs[17] += state[18 + k] * du[17][k];
    if (lapse_gauge == 0) {{
        rhs[17] -= 2.0 * state[17] * {klapse};
    }} else if (lapse_gauge == 2) {{
        rhs[17] += prescribed_dalpha_dt;
    }} else if (lapse_gauge == 3) {{
        rhs[17] -= harmonic_f * state[17] * state[17] * {klapse};
    }}
    /* shift: integrated Gamma-driver, frozen when eta_shift = 0 */
    for (k = 0; k < 3; k++) rhs[18 + k] = eta_shift * (state[14 + k] - state[18 + k]);
}}

{con_sig}
{{
    double gi[6];

    {form}_inverse_metric(state, gi);
{con}
}}
"""
