#!/bin/bash
#SBATCH --job-name=tgap-setup
#SBATCH --output=logs/setup_%j.out
#SBATCH --error=logs/setup_%j.out
#
# Stage 0 as a Slurm job rather than a login-node command.
#
# This is possible because compute nodes here DO have outbound network -- verified
# directly: curl to ftp.ncbi.nlm.nih.gov and rfam.org both returned 200 from a job
# on a test node. Many clusters firewall compute nodes, so submit_all.sh keeps the
# login-node path as a fallback (TGAP_SETUP_ON_LOGIN=1); check before assuming.
#
# cpus-per-task, mem and time come from submit_all.sh / slurm/config.sh.
# The work here is network- and IO-bound, so it asks for little CPU.

set -euo pipefail

cd "${TGAP_ROOT:?set by submit_all.sh}"
eval "$TGAP_ENV_SETUP"

THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"

echo "[$(date +%T)] node=$(hostname) results=$TGAP_RESULTS"

echo "[$(date +%T)] 00 fetch genomes  ${TGAP_FETCH_ARGS:-}"
# shellcheck disable=SC2086
python -I scripts/00_fetch_genomes.py ${TGAP_FETCH_ARGS:-}

echo "[$(date +%T)] 01 fetch models"
python -I scripts/01_fetch_models.py --clean

echo "[$(date +%T)] build tier E artifact floor"
python -I scripts/build_tier_e.py

N=$(($(wc -l < "$TGAP_RESULTS/tables/genome_tiers.tsv") - 1))
echo "[$(date +%T)] setup done: $N genomes in the table"
awk -F'\t' 'NR>1{c[$2]++} END{for (t in c) printf "    tier %s: %d\n", t, c[t]}' \
    "$TGAP_RESULTS/tables/genome_tiers.tsv" | sort
