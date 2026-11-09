#!/usr/bin/env bash
# Overnight AwA gauge-wave robustness.
# Usage: scripts/run_awa_long.sh [ncross]
# Default ncross=1000. Rebuilds nrtest if needed, then runs the full suite
# with NR_AWA_NCROSS set so test_awa_gauge_wave_long uses that many crossings.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
NCROSS="${1:-1000}"
export NR_AWA_NCROSS="$NCROSS"
echo "Running nrtest with NR_AWA_NCROSS=$NR_AWA_NCROSS"
make -C "$ROOT/build" all
"$ROOT/bin/nrtest"
