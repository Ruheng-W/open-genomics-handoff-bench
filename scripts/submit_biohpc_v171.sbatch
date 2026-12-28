#!/usr/bin/env bash
#SBATCH --job-name=oghb_v171_retest
#SBATCH --partition=256GBv2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=results/slurm_v171_%j.out
#SBATCH --error=results/slurm_v171_%j.err

# Submit with sbatch scripts/submit_biohpc_v171.sbatch from the standalone archive checkout.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the benchmark root}"
exec /usr/bin/bash scripts/run_v171_retest_biohpc.sh
