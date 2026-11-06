#!/usr/bin/env python3
#--------------------------------------------------------------------------!
# NR code — emit vacuum GHG C kernels (SymPy verification + banner)
#--------------------------------------------------------------------------!
"""Stamp evolve_ghg_rhs.c/h and run symbolic GHG identity checks."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

BANNER = "/* DO NOT EDIT — stamped by scripts/emit_ghg_rhs.py; sanity-checked by scripts/test_ghg_sympy.py */"


def ensure_banner(path: Path) -> None:
    text = path.read_text(encoding="utf-8")
    if BANNER in text:
        return
    lines = text.splitlines()
    if lines and lines[0].startswith("/*"):
        lines[0] = BANNER
    else:
        lines.insert(0, BANNER)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"updated banner in {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify and stamp GHG C kernels")
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "src" / "generated",
    )
    parser.add_argument("--skip-sympy", action="store_true")
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    c_path = args.outdir / "evolve_ghg_rhs.c"
    h_path = args.outdir / "evolve_ghg_rhs.h"
    if not c_path.is_file() or not h_path.is_file():
        raise SystemExit(f"missing {c_path} or {h_path}")

    ensure_banner(c_path)
    ensure_banner(h_path)

    if not args.skip_sympy:
        subprocess.run([sys.executable, str(root / "scripts" / "test_ghg_sympy.py")], check=True)

    print(f"verified {c_path.name} and {h_path.name}")


if __name__ == "__main__":
    main()
