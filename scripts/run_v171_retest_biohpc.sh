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
mkdir -p results work_v171/checkpoints
exec 9>work_v171/driver.lock
flock -n 9 || { echo "Cannot acquire exclusive retest lock" >&2; exit 3; }

WORK="/tmp/oghb_v171_${SLURM_JOB_ID}"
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

for arm in 170 171; do
    env_dir="$WORK/venv_scansion_$arm"
    "$PY_BIN" -m venv "$env_dir"
    py="$env_dir/bin/python"
    if [[ "$arm" == 170 ]]; then
        "$py" -m pip install --quiet "scansion==1.7.0"
        "$py" -m pip freeze --exclude scansion > "$WORK/runtime.txt"
    else
        "$py" -m pip install --quiet -c "$WORK/runtime.txt" "scansion==1.7.1"
    fi
    "$py" -m pip check
done

"$driver" -B scripts/m1_retest_v171.py \
    --scansion-170-bin "$WORK/venv_scansion_170/bin/scansion" \
    --scansion-171-bin "$WORK/venv_scansion_171/bin/scansion" \
    --threads "$THREADS" --check-fdr --work-dir "$WORK/run" \
    --checkpoint-dir "$ROOT/work_v171/checkpoints" \
    --out-json "$ROOT/results/m1_retest_v171.json"
echo "Non-blind retest complete. Check results/m1_retest_v171.json."
