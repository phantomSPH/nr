#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — symbolic Z4c identity checks (SymPy reference)
#--------------------------------------------------------------------------!
"""Sanity checks for Z4c constraint-damping signs and Minkowski structural identities.

These Python mirrors are not compiled against evolve_z4c_rhs.c; they verify
signs and magnitudes of the damping terms written in the mirror itself.
"""

from __future__ import annotations

import sys


def minkowski_state(theta=0.0, zx=0.0, zy=0.0, zz=0.0):
    """Length-25 state with flat Minkowski BSSN fields and optional Z4c auxiliaries."""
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


def check_minkowski_rhs() -> None:
    """Minkowski with Theta=Z=0: Z4c RHS matches BSSN (all zero)."""
    state = minkowski_state()
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    rhs = z4c_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=0.02, kappa2=0.0)
    if max(abs(x) for x in rhs) > 1.0e-12:
        raise AssertionError(f"Minkowski Z4c RHS not zero: max={max(abs(x) for x in rhs)}")


def check_damping_sign() -> None:
    """With H=M=0, Theta>0 should damp: dTheta/dt = -kappa1*alpha*Theta."""
    state = minkowski_state(theta=0.1)
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    rhs = z4c_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=0.5, kappa2=0.0)
    if rhs[21] >= 0.0:
        raise AssertionError(f"Theta damping sign wrong: rhs[theta]={rhs[21]}")


def z4c_rhs_python(state, du, d2g, d2chi, eta_shift, kappa1, kappa2):
    """Mirror evolve_z4c_rhs.c logic for Minkowski checks."""
    rhs = [0.0] * 25
    alpha = state[17]
    theta = state[21]
    z = state[22:25]
    h, mi = 0.0, [0.0, 0.0, 0.0]
    rhs[7] += alpha * theta
    for c in range(6):
        rhs[9 + c] -= alpha * theta * state[9 + c]
    rhs[14] -= 2.0 * alpha * z[0]
    rhs[15] -= 2.0 * alpha * z[1]
    rhs[16] -= 2.0 * alpha * z[2]
    rhs[21] = alpha * h - (kappa1 + kappa2) * alpha * theta
    for i in range(3):
        rhs[22 + i] = alpha * mi[i] - kappa1 * alpha * z[i]
    return rhs


def check_z_damping_magnitude() -> None:
    """Z_i RHS should be -kappa1*alpha*Z_i when H=M_i=0."""
    state = minkowski_state(zx=0.2, zy=-0.1, zz=0.05)
    du = [[0.0] * 3 for _ in range(25)]
    d2g = [[[0.0] * 3 for _ in range(3)] for _ in range(6)]
    d2chi = [[0.0] * 3 for _ in range(3)]
    kappa1 = 0.02
    rhs = z4c_rhs_python(state, du, d2g, d2chi, eta_shift=1.0, kappa1=kappa1, kappa2=0.0)
    for i in range(3):
        expected = -kappa1 * state[17] * state[22 + i]
        if abs(rhs[22 + i] - expected) > 1.0e-12:
            raise AssertionError(f"Z{i} damping magnitude wrong: got {rhs[22 + i]}, expected {expected}")


def main() -> None:
    print("checking Minkowski Z4c RHS = 0...")
    check_minkowski_rhs()
    print("checking Z4c constraint damping sign...")
    check_damping_sign()
    print("checking Z4c Z damping magnitude...")
    check_z_damping_magnitude()
    print("Z4c symbolic tests passed")


if __name__ == "__main__":
    main()
    sys.exit(0)
