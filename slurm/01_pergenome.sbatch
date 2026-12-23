#!/bin/bash
#SBATCH --job-name=tgap-genome
#SBATCH --output=logs/pergenome_%A_%a.out
#SBATCH --error=logs/pergenome_%A_%a.out
#
# cpus-per-task, mem and time are supplied by submit_all.sh from slurm/config.sh,
# so the CPU budget lives in one place. The values here would otherwise silently
# disagree with the array throttle.
#
# Array task: everything that can be done for one genome on its own.
#   02 re-annotate (Prodigal, per-genome genetic code)
#   03 tRNA detection (tRNAscan-SE x2 + ARAGORN)
#   04 HMM + Infernal screen
#   05 codon counts
#
# Each task writes results/shards/<kind>/<accession>.tsv and touches no shared
# table -- concurrent appends to one file lose rows silently.
#
# Submit via slurm/submit_all.sh, which sets the array size from the genome table.

set -euo pipefail

cd "${TGAP_ROOT:?set by submit_all.sh}"
eval "$TGAP_ENV_SETUP"

ACC_LIST="${TGAP_RESULTS}/tables/accessions.txt"
ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$ACC_LIST")

if [ -z "$ACC" ]; then
  echo "no accession at line ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

THREADS="${SLURM_CPUS_PER_TASK:-2}"

# Pin every threading layer to the allocation. tRNAscan-SE, OpenMP and OpenBLAS all
# default to "use every core on the machine"; with 12 tasks sharing a 24-core node
# that oversubscribes it ~12x and the array runs slower than serial.
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"

echo "[$(date +%T)] task ${SLURM_ARRAY_TASK_ID}: $ACC on $(hostname), ${THREADS} cpu(s)"

run_step () {
  local script="$1"; shift
  echo "[$(date +%T)] --> $script $ACC"
  python -I "scripts/$script" --accession "$ACC" "$@"
}

run_step 02_reannotate.py
run_step 03_trnascan.py --threads "$THREADS"
run_step 04_hmm_screen.py --threads "$THREADS"
run_step 05_codon_usage.py

echo "[$(date +%T)] done: $ACC"
