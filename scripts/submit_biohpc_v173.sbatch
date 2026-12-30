#!/usr/bin/env bash
#SBATCH --job-name=oghb_v173_retest
#SBATCH --partition=256GBv2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=results/slurm_v173_%j.out
#SBATCH --error=results/slurm_v173_%j.err

# Submit with sbatch scripts/submit_biohpc_v173.sbatch from the standalone archive checkout.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the benchmark root}"
exec /usr/bin/bash scripts/run_v173_retest_biohpc.sh
