#!/usr/bin/env bash
# Run from the standalone checkout. All downloads and caller outputs are node-local.
set -euo pipefail
umask 077
export PATH="/usr/bin:/usr/local/bin:/bin:$PATH"
unset CURL_CA_BUNDLE SSL_CERT_FILE PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_INPUT=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$ROOT"
PY_BIN=/usr/bin/python3.12
THREADS="${SLURM_CPUS_PER_TASK:-8}"
JOB="${SLURM_JOB_ID:?run inside a SLURM allocation}"
[[ "$JOB" =~ ^[0-9]+$ && "$THREADS" =~ ^[1-9][0-9]*$ ]] || exit 2
[[ -x "$PY_BIN" ]] || { echo "Python 3.12 unavailable" >&2; exit 2; }
export OMP_NUM_THREADS="$THREADS"
mkdir -p results work_v173/checkpoints
exec 9>work_v173/driver.lock
flock -n 9 || { echo "Cannot acquire exclusive retest lock" >&2; exit 3; }

WORK="/tmp/oghb_v173_${SLURM_JOB_ID}"
# Never reuse or clean a directory we did not create.
mkdir -m 700 "$WORK"
trap 'rm -rf -- "$WORK"' EXIT
export PIP_CACHE_DIR="$WORK/pip_cache" TMPDIR="$WORK/tmp"
mkdir "$PIP_CACHE_DIR" "$TMPDIR"
free_kb=$(df -Pk "$WORK" | awk 'NR==2 {print $4}')
(( free_kb >= 20971520 )) || { echo "Insufficient local scratch" >&2; exit 4; }

"$PY_BIN" -m venv "$WORK/driver_venv"
driver="$WORK/driver_venv/bin/python"
# evaluate_single_genome imports Pyrodigal. Comparators still come from the archive.
"$driver" -m pip install --quiet "pyrodigal==3.7.1"
"$driver" -B scripts/render_report.py --audit-only

# Audit historical observations without installing either historical caller.
"$driver" -B scripts/render_v171_followup.py --audit-only
"$driver" -B scripts/test_v173_retest.py

# Match the archived inference dependencies. No unpinned fallback.
env_dir="$WORK/venv_scansion_173"
"$PY_BIN" -m venv "$env_dir"
py="$env_dir/bin/python"
"$py" -m pip install --quiet "scansion==1.7.3" "numpy==2.6.0" "onnxruntime==1.32.0"
"$py" -m pip check

"$driver" -B scripts/m1_retest_v173.py \
    --scansion-173-bin "$env_dir/bin/scansion" \
    --threads "$THREADS" --work-dir "$WORK/run" \
    --checkpoint-dir "$ROOT/work_v173/checkpoints" \
    --out-json "$ROOT/results/m1_retest_v173.json"
echo "Non-blind retest complete. Check results/m1_retest_v173.json."
