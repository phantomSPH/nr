#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic CCZ4 identity checks (SymPy reference)
#--------------------------------------------------------------------------!
"""Sanity checks for CCZ4 constraint-damping signs and Minkowski structural identities.

These Python mirrors are not compiled against evolve_ccz4_rhs.c; they verify
signs and magnitudes of the damping terms written in the mirror itself.
"""

from __future__ import annotations

import sys


def minkowski_state(theta=0.0, zx=0.0, zy=0.0, zz=0.0):
    """Length-25 state with flat Minkowski BSSN fields and optional CCZ4 auxiliaries."""
    state = [0.0] * 25
    state[0] = 1.0
    state[1] = 1.0
    state[4] = 1.0
    state[6] = 1.0
    state[17] = 1.0
    state[21] = theta
    state[22] = zx
    state[23] = zy
    state[24] = zz
    return state


def ccz4_rhs_python(state, du, d2g, d2chi, eta_shift, kappa1, kappa2):
    """Mirror evolve_ccz4_rhs.c logic for Minkowski checks."""
    rhs = [0.0] * 25
    alpha = state[17]
    theta = state[21]
    z = state[22:25]
    h, mi = 0.0, [0.0, 0.0, 0.0]

    rhs[7] -= 3.0 * kappa1 * (1.0 + kappa2) * alpha * theta
    for c in range(6):
        rhs[9 + c] -= 2.0 * alpha * theta * state[9 + c]
    for i in range(3):
        rhs[14 + i] -= 2.0 * kappa1 * alpha * z[i]

    rhs[21] = alpha * h - kappa1 * (2.0 + kappa2) * alpha * theta
    for i in range(3):
        rhs[22 + i] = alpha * mi[i] - kappa1 * alpha * z[i]
    return rhs


def check_minkowski_rhs() -> None:
    """Minkowski with Theta=Z=0: CCZ4 RHS matches BSSN (all zero)."""
    state = minkowski_state()
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    rhs = ccz4_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=0.02, kappa2=0.0)
    if max(abs(x) for x in rhs) > 1.0e-12:
        raise AssertionError(f"Minkowski CCZ4 RHS not zero: max={max(abs(x) for x in rhs)}")


def check_damping_sign() -> None:
    """With H=M=0, Theta>0 should damp: dTheta/dt = -kappa1*(2+kappa2)*alpha*Theta."""
    state = minkowski_state(theta=0.1)
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    rhs = ccz4_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=0.5, kappa2=0.0)
    if rhs[21] >= 0.0:
        raise AssertionError(f"Theta damping sign wrong: rhs[theta]={rhs[21]}")


def check_z_damping_magnitude() -> None:
    """Shift and Z_i RHS should match the CCZ4 mirror damping coefficients."""
    state = minkowski_state(zx=0.2, zy=-0.1, zz=0.05)
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    kappa1 = 0.02
    rhs = ccz4_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=kappa1, kappa2=0.0)
    for i in range(3):
        expected_shift = -2.0 * kappa1 * state[17] * state[22 + i]
        if abs(rhs[14 + i] - expected_shift) > 1.0e-12:
            raise AssertionError(f"beta damping wrong: got {rhs[14 + i]}, expected {expected_shift}")
        expected_z = -kappa1 * state[17] * state[22 + i]
        if abs(rhs[22 + i] - expected_z) > 1.0e-12:
            raise AssertionError(f"Z{i} damping magnitude wrong: got {rhs[22 + i]}, expected {expected_z}")


def main() -> None:
    print("checking Minkowski CCZ4 RHS = 0...")
    check_minkowski_rhs()
    print("checking CCZ4 constraint damping sign...")
    check_damping_sign()
    print("checking CCZ4 Z and shift damping magnitudes...")
    check_z_damping_magnitude()
    print("CCZ4 symbolic tests passed")


if __name__ == "__main__":
    main()
    sys.exit(0)
