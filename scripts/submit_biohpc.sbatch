#!/usr/bin/env bash
#SBATCH --job-name=oghb_v113_blind
#SBATCH --partition=256GBv2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=work_blind_run/slurm_%j.out
#SBATCH --error=work_blind_run/slurm_%j.err

set -euo pipefail
export FROZEN_SHA="5ca6430c59edffcef58b6337d414d4ffe3efa9e99033d9bb9665d613ebac1377"
export PY_BIN="/usr/bin/python3.12"
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
mkdir -p work_blind_run
bash scripts/run_blind_linux_hpc.sh "$PWD/work_blind_run" "${SLURM_CPUS_PER_TASK:-8}"
