#!/bin/bash
#SBATCH --job-name=tgap-reads
#SBATCH --partition=main
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/reads_%j.out
# Step 11. Streams each source run from ENA and keeps only the reads that map to
# the closed genome, so peak disk is the recruited subset, not the run.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"      # submit from the repository root
mkdir -p logs
export TGAP_ROOT=$PWD TGAP_RESULTS="${TGAP_RESULTS:-$PWD/results}"
source "${TGAP_CONDA:-$HOME/miniconda3}/etc/profile.d/conda.sh" && conda activate tgap
export OMP_NUM_THREADS=8
python -I scripts/11_read_validation.py --threads 8 "$@"
echo DONE
