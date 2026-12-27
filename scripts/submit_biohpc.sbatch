#!/usr/bin/env bash
#SBATCH --job-name=oghb_v113_blind
#SBATCH --partition=256GBv2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=results/slurm_%j.out
#SBATCH --error=results/slurm_%j.err

set -euo pipefail
export FROZEN_SHA="5ca6430c59edffcef58b6337d414d4ffe3efa9e99033d9bb9665d613ebac1377"
export PY_BIN="/usr/bin/python3.12"
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
mkdir -p results
WORK_LOCAL="/tmp/oghb_${SLURM_JOB_ID:-manual}"
trap 'rm -rf "$WORK_LOCAL"' EXIT
bash scripts/run_blind_linux_hpc.sh "$WORK_LOCAL" "${SLURM_CPUS_PER_TASK:-8}"
