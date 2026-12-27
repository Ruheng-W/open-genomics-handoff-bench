#!/usr/bin/env bash
# End-to-end serial blind execution helper for Linux / HPC (or local host after freeing >= 20 GiB).
# Enforces REAL pre-blind synthetic parity gate (m2_runner --mode preflight) BEFORE any blind download.
# Usage:
#   FROZEN_SHA="<exact sha256 of PROTOCOL_v1.1.3.md>" bash scripts/run_blind_linux_hpc.sh [WORK_ROOT] [THREADS]
set -euo pipefail

# Prefer system /usr/bin tools (avoids broken conda curl CAfile paths on HPC nodes)
export PATH="/usr/bin:/usr/local/bin:/bin:$PATH"
if [[ -f /opt/rh/gcc-toolset-14/enable ]]; then
  # Match PyPI manylinux_2_28 GCC 14 toolchain when rebuilding instrumented CLADON native libraries
  source /opt/rh/gcc-toolset-14/enable
fi
unset CURL_CA_BUNDLE SSL_CERT_FILE || true

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK_ROOT="${1:-$REPO_ROOT/work_blind_run}"
THREADS="${2:-8}"
PY_BIN="${PY_BIN:-/usr/bin/python3.12}"
if [[ ! -x "$PY_BIN" ]]; then
  PY_BIN="$(command -v python3.12 || command -v python3)"
fi

if [[ -z "${FROZEN_SHA:-}" ]]; then
  echo "ERROR: set FROZEN_SHA to the frozen PROTOCOL_v1.1.3.md SHA-256 before running." >&2
  exit 2
fi

mkdir -p "$WORK_ROOT/pip_cache" "$WORK_ROOT/tmp"
export PIP_CACHE_DIR="$WORK_ROOT/pip_cache"
export TMPDIR="$WORK_ROOT/tmp"
AVAIL_KB=$(df -Pk "$WORK_ROOT" | awk 'NR==2 {print $4}')
if (( AVAIL_KB < 20971520 )); then
  echo "REFUSED: less than 20 GiB free at $WORK_ROOT (available=$((AVAIL_KB / 1048576)) GiB)." >&2
  exit 3
fi

echo "[0/6] Setting up isolated Python driver venv (numpy, scipy) using $PY_BIN..."
DRV_VENV="$WORK_ROOT/driver_venv"
if [[ ! -x "$DRV_VENV/bin/python" ]]; then
  "$PY_BIN" -m venv "$DRV_VENV"
  "$DRV_VENV/bin/pip" install --quiet --upgrade pip
  "$DRV_VENV/bin/pip" install --quiet numpy scipy
fi
DRV_PY="$DRV_VENV/bin/python"

echo "[1/6] Running offline v1.1.3 guard unit tests..."
"$DRV_PY" "$REPO_ROOT/scripts/test_v113_guards.py"

echo "[2/6] Running REAL pre-blind CLADON synthetic wheel/train/RC/held-out parity gate (0 blind downloads)..."
"$DRV_PY" "$REPO_ROOT/scripts/m2_runner.py" \
  --mode preflight \
  --omp-threads "$THREADS" \
  --work-dir "$WORK_ROOT/work_m2" \
  --out-json "$REPO_ROOT/results/m2_preflight_v113.json"

echo "[3/6] Running Module 1 blind holdout (threads=$THREADS)..."
M1_VENV="$WORK_ROOT/m1_venv"
if [[ ! -x "$M1_VENV/bin/python" ]]; then
  "$PY_BIN" -m venv "$M1_VENV"
  "$M1_VENV/bin/pip" install --quiet --upgrade pip
  "$M1_VENV/bin/pip" install --quiet scansion==1.7.0 pyrodigal==3.7.1 parallax-align==0.21.0 panbiota==0.3.0
fi
"$M1_VENV/bin/python" "$REPO_ROOT/scripts/m1_runner.py" \
  --mode blind \
  --approved-protocol-sha256 "$FROZEN_SHA" \
  --threads "$THREADS" \
  --work-dir "$WORK_ROOT/work_m1" \
  --out-json "$REPO_ROOT/results/m1_blind_v113.json"
rm -rf "$M1_VENV" "$WORK_ROOT/work_m1/runs"

echo "[4/6] Running Module 2 blind holdout (omp_threads=$THREADS, reusing preflight-verified CLADON venvs)..."
"$DRV_PY" "$REPO_ROOT/scripts/m2_runner.py" \
  --mode blind \
  --approved-protocol-sha256 "$FROZEN_SHA" \
  --omp-threads "$THREADS" \
  --work-dir "$WORK_ROOT/work_m2" \
  --out-json "$REPO_ROOT/results/m2_blind_v113.json"
rm -rf "$WORK_ROOT/work_m2/cladon_envs"

echo "[5/6] Adjudicating blind P1-P4 verdicts..."
"$DRV_PY" "$REPO_ROOT/scripts/decide.py" \
  --m1-json "$REPO_ROOT/results/m1_blind_v113.json" \
  --m2-json "$REPO_ROOT/results/m2_blind_v113.json" \
  --out-json "$REPO_ROOT/results/blind_verdicts_v113.json"

echo "[6/6] Auditing per-record completion status (zero silent failure masking)..."
"$DRV_PY" - "$REPO_ROOT/results/m1_blind_v113.json" "$REPO_ROOT/results/m2_blind_v113.json" <<'PYEOF'
import json, sys
m1 = json.load(open(sys.argv[1]))
m2 = json.load(open(sys.argv[2]))
m1_ok = [g["accession"] for g in m1.get("genomes", []) if g.get("status") == "ok"]
m1_bad = [(g["accession"], g.get("status"), g.get("error", "")) for g in m1.get("genomes", []) if g.get("status") != "ok"]
m2_ok = [k for k, v in m2.get("datasets", {}).items() if v.get("status") == "ok"]
m2_bad = [(k, v.get("status"), v.get("error", "")) for k, v in m2.get("datasets", {}).items() if v.get("status") != "ok"]
print(f"M1 status: {len(m1_ok)} ok, {len(m1_bad)} non-ok")
for row in m1_bad:
    print("  M1 NON-OK:", row)
print(f"M2 status: {len(m2_ok)} ok, {len(m2_bad)} non-ok")
for row in m2_bad:
    print("  M2 NON-OK:", row)
PYEOF

echo "Complete. Results saved under $REPO_ROOT/results/."
