#!/bin/bash
#SBATCH --job-name=tgap-joint
#SBATCH --output=logs/joint_%j.out
#SBATCH --error=logs/joint_%j.out
#
# cpus-per-task, mem and time come from submit_all.sh / slurm/config.sh.
#
# Everything that needs all genomes at once. Runs after the array completes.
#
#   collect  merge shards, report any genome whose array task died
#   06       rescue -- decides presence; MUST run before scoring
#   07       gap score
#   08       controls, regression, residual outliers
#   10       figures
#
# Note the order: rescue precedes scoring. HMM trusted cutoffs reject divergent
# symbiont orthologs (tier-A genomes scored 0/27 synthetases above cutoff), so
# treating "passes cutoff" as "present" reproduces the artifact the project exists
# to avoid.

set -euo pipefail

cd "${TGAP_ROOT:?set by submit_all.sh}"
eval "$TGAP_ENV_SETUP"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"

echo "[$(date +%T)] collect shards"
python -I scripts/collect.py

echo "[$(date +%T)] 06 rescue"
python -I scripts/06_rescue.py --threads "$THREADS"

echo "[$(date +%T)] 05 codon usage (joint rebuild after rescue)"
python -I scripts/05_codon_usage.py

echo "[$(date +%T)] 07 gap score"
python -I scripts/07_gap_score.py

echo "[$(date +%T)] 08 stats"
python -I scripts/08_stats.py

echo "[$(date +%T)] 10 figures"
python -I scripts/10_figures.py

echo "[$(date +%T)] done -- see results/tables/gap_scores.tsv and figures/"
