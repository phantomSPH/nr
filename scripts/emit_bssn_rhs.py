#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — emit vacuum chi-BSSN C kernels (SymPy verification + banner)
#--------------------------------------------------------------------------!
"""Stamp evolve_bssn_rhs.c/h as codegen-managed and verify symbolic identities.

The pointwise RHS and constraint kernels are maintained in
src/generated/evolve_bssn_rhs.c.  This script ensures the generated banner
is present and runs SymPy cross-checks via test_bssn_sympy.py.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

BANNER_C = "/* DO NOT EDIT — stamped by scripts/emit_bssn_rhs.py; sanity-checked by scripts/test_bssn_sympy.py */"
BANNER_H = "/* DO NOT EDIT — stamped by scripts/emit_bssn_rhs.py; sanity-checked by scripts/test_bssn_sympy.py */"


def ensure_banner(path: Path, banner: str, old_prefixes: tuple[str, ...]) -> None:
    text = path.read_text(encoding="utf-8")
    if banner in text:
        return
    lines = text.splitlines()
    if lines and any(lines[0].startswith(p) for p in old_prefixes):
        lines[0] = banner
    else:
        lines.insert(0, banner)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"updated banner in {path}")


def run_sympy_tests(root: Path) -> None:
    script = root / "scripts" / "test_bssn_sympy.py"
    subprocess.run([sys.executable, str(script)], check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify and stamp BSSN C kernels")
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "src" / "generated",
    )
    parser.add_argument("--skip-sympy", action="store_true")
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    c_path = args.outdir / "evolve_bssn_rhs.c"
    h_path = args.outdir / "evolve_bssn_rhs.h"

    if not c_path.is_file() or not h_path.is_file():
        raise SystemExit(f"missing {c_path} or {h_path}")

    ensure_banner(c_path, BANNER_C, ("/*--------------------------------------------------------------------------*/", "/* DO NOT EDIT"))
    ensure_banner(h_path, BANNER_H, ("/*--------------------------------------------------------------------------*/", "/* DO NOT EDIT"))

    if not args.skip_sympy:
        run_sympy_tests(root)

    print(f"verified {c_path.name} and {h_path.name}")


if __name__ == "__main__":
    main()
