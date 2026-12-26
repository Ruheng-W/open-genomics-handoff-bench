#!/usr/bin/env bash
# End-to-end serial blind execution helper for Linux / HPC (or local host after freeing >= 20 GiB).
# Usage:
#   FROZEN_SHA="<exact sha256 of PROTOCOL_v1.1.3.md>" bash scripts/run_blind_linux_hpc.sh [WORK_ROOT] [THREADS]
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK_ROOT="${1:-$REPO_ROOT/work_blind_run}"
THREADS="${2:-4}"
PY_BIN="${PY_BIN:-python3.12}"

if [[ -z "${FROZEN_SHA:-}" ]]; then
  echo "ERROR: set FROZEN_SHA to the frozen PROTOCOL_v1.1.3.md SHA-256 before running." >&2
  exit 2
fi

mkdir -p "$WORK_ROOT"
AVAIL_KB=$(df -Pk "$WORK_ROOT" | awk 'NR==2 {print $4}')
if (( AVAIL_KB < 20971520 )); then
  echo "REFUSED: less than 20 GiB free at $WORK_ROOT (available=$((AVAIL_KB / 1048576)) GiB)." >&2
  exit 3
fi

echo "[1/5] Running offline v1.1.3 guard unit tests..."
"$PY_BIN" "$REPO_ROOT/scripts/test_v113_guards.py"

echo "[2/5] Running Module 1 blind holdout (threads=$THREADS)..."
M1_VENV="$WORK_ROOT/m1_venv"
"$PY_BIN" -m venv "$M1_VENV"
"$M1_VENV/bin/pip" install --quiet --upgrade pip
"$M1_VENV/bin/pip" install --quiet scansion==1.7.0 pyrodigal==3.7.1 parallax-align==0.21.0 panbiota==0.3.0
"$M1_VENV/bin/python" "$REPO_ROOT/scripts/m1_runner.py" \
  --mode blind \
  --approved-protocol-sha256 "$FROZEN_SHA" \
  --threads "$THREADS" \
  --work-dir "$WORK_ROOT/work_m1" \
  --out-json "$REPO_ROOT/results/m1_blind_v113.json"
rm -rf "$M1_VENV" "$WORK_ROOT/work_m1/runs"

echo "[3/5] Running Module 2 blind holdout (omp_threads=$THREADS)..."
"$PY_BIN" "$REPO_ROOT/scripts/m2_runner.py" \
  --mode blind \
  --approved-protocol-sha256 "$FROZEN_SHA" \
  --omp-threads "$THREADS" \
  --work-dir "$WORK_ROOT/work_m2" \
  --out-json "$REPO_ROOT/results/m2_blind_v113.json"
rm -rf "$WORK_ROOT/work_m2/cladon_envs"

echo "[4/5] Adjudicating blind P1-P4 verdicts..."
"$PY_BIN" "$REPO_ROOT/scripts/decide.py" \
  --m1-json "$REPO_ROOT/results/m1_blind_v113.json" \
  --m2-json "$REPO_ROOT/results/m2_blind_v113.json" \
  --out-json "$REPO_ROOT/results/blind_verdicts_v113.json"

echo "[5/5] Complete. Results saved under $REPO_ROOT/results/."
