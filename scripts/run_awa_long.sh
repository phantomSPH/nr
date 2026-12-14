#!/usr/bin/env bash
# Overnight AwA gauge-wave robustness.
# Usage: scripts/run_awa_long.sh [ncross]
# Default ncross=1000. Rebuilds nrtest if needed, then runs the full suite
# with NR_AWA_NCROSS set so test_awa_gauge_wave_long uses that many crossings.
#
# Copyright (c) 2026 Daniel Price and contributors
# This is free software; you are welcome to redistribute it under the
# terms of the GNU Lesser General Public License, version 2.1 or later
# (see LICENSE). It is distributed "AS IS", with ABSOLUTELY NO WARRANTY.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
NCROSS="${1:-1000}"
export NR_AWA_NCROSS="$NCROSS"
echo "Running nrtest with NR_AWA_NCROSS=$NR_AWA_NCROSS"
make -C "$ROOT/build" all
"$ROOT/bin/nrtest"
