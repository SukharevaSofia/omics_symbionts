#!/bin/bash
#
# Submit the whole pipeline as three chained SLURM jobs.
#
#   ./slurm/submit_all.sh                 # full set
#   ./slurm/submit_all.sh --max-per-tier 150
#   ./slurm/submit_all.sh --resume        # skip setup, re-run array + joint
#   ./slurm/submit_all.sh --retry         # re-run ONLY genomes missing a shard
#
# Stage 0 (setup) runs on the login node: it downloads genomes and model
# libraries, which needs outbound network that compute nodes often lack.
# Stages 1 and 2 are sbatch jobs chained with --dependency=afterok.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
cd "$TGAP_ROOT"

RESUME=0; RETRY=0; FETCH_ARGS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --resume) RESUME=1; shift ;;
    --retry)  RESUME=1; RETRY=1; shift ;;
    *) FETCH_ARGS+=("$1"); shift ;;
  esac
done

tgap_check_cpus || exit 1
tgap_check_queue

eval "$TGAP_ENV_SETUP"
TABLES="$TGAP_RESULTS/tables"
mkdir -p "$TABLES"
ACC_LIST="$TABLES/accessions.txt"

mapfile -t SB < <(sb_common)

# --- stage 0: setup ------------------------------------------------------
# Submitted as a job, because compute nodes here have outbound network and the
# login node is not for heavy work. TGAP_SETUP_ON_LOGIN=1 falls back to running it
# here, for a cluster that firewalls compute nodes.
SETUP_ID=""
if [ "$RESUME" -eq 0 ]; then
  if [ "${TGAP_SETUP_ON_LOGIN:-0}" = "1" ]; then
    echo "== stage 0 on the login node (TGAP_SETUP_ON_LOGIN=1)"
    python -I scripts/00_fetch_genomes.py "${FETCH_ARGS[@]}"
    python -I scripts/01_fetch_models.py --clean
    python -I scripts/build_tier_e.py
  else
    export TGAP_FETCH_ARGS="${FETCH_ARGS[*]}"
    SETUP_ID=$(sbatch "${SB[@]}" \
      --cpus-per-task="$TGAP_SETUP_CPUS" \
      --mem="$TGAP_SETUP_MEM" \
      --time="$TGAP_SETUP_TIME" \
      --export=ALL,TGAP_ROOT,TGAP_RESULTS,TGAP_ENV_SETUP,TGAP_FETCH_ARGS \
      "$HERE/00_setup.sbatch")
    echo "== stage 0 setup job: $SETUP_ID"
  fi
else
  echo "== stage 0 skipped (--resume)"
fi

# The array size comes from genome_tiers.tsv, which stage 0 writes. If stage 0 is
# still queued that table does not exist yet, so submit the array as a dependent
# job that builds its own index at run time.
if [ -n "$SETUP_ID" ]; then
  cat > "$TABLES/.pending_setup" <<EOF
stage 0 job $SETUP_ID is building the genome table.
Re-run './slurm/submit_all.sh --resume' once it finishes to size and submit the array.
EOF
  echo
  echo "Stage 0 must finish before the array can be sized (the array length is the"
  echo "number of genomes, which stage 0 decides). Watch it, then continue:"
  echo "   sacct -j $SETUP_ID -X -o JobID,State,Elapsed"
  echo "   ./slurm/submit_all.sh --resume"
  exit 0
fi

[ -s "$TABLES/genome_tiers.tsv" ] || { echo "genome_tiers.tsv missing -- run stage 0 first" >&2; exit 1; }

# --- build the array index ----------------------------------------------
if [ "$RETRY" -eq 1 ]; then
  # Only genomes with no gene-calls shard, i.e. whose task did not finish.
  awk -F'\t' 'NR>1{print $1}' "$TABLES/genome_tiers.tsv" | while read -r a; do
    [ -s "$TGAP_RESULTS/shards/genes/$a.tsv" ] || echo "$a"
  done > "$ACC_LIST"
  echo "== retry mode: $(wc -l < "$ACC_LIST") genome(s) still missing"
  [ -s "$ACC_LIST" ] || { echo "nothing to retry"; exit 0; }
else
  awk -F'\t' 'NR>1{print $1}' "$TABLES/genome_tiers.tsv" > "$ACC_LIST"
fi

N=$(wc -l < "$ACC_LIST")
echo "== $N genomes; $TGAP_MAX_CONCURRENT concurrent tasks x $TGAP_CPUS_PER_TASK cpu"

# Wall-clock estimate from measured per-genome cost, so a surprising number shows up
# before the queue does rather than two hours into it.
#
# Measured at 2 threads: 112 kb symbiont 19 s, 4.6 Mb E. coli 144 s. tRNAscan-SE
# dominates and scales with sequence length, so cost ~ 30 s fixed + 31 s/Mb. Tier C
# (1-3 Mb) dominates the total; use --max-per-tier to trade breadth for wall time.
EST_MIN=$(awk -F'\t' -v conc="$TGAP_MAX_CONCURRENT" '
  NR>1 && $5 ~ /^[0-9]+$/ { total += 30 + 31 * ($5 / 1000000) }
  NR>1 && $5 !~ /^[0-9]+$/ { total += 150 }
  END { printf "%d", (total / conc) / 60 + 1 }' "$TABLES/genome_tiers.tsv")
echo "   stage 1 estimate: ~${EST_MIN} min of array wall time"


# --- stage 1: per-genome array ------------------------------------------
ARRAY_ID=$(sbatch "${SB[@]}" \
  --array="1-${N}%${TGAP_MAX_CONCURRENT}" \
  --cpus-per-task="$TGAP_CPUS_PER_TASK" \
  --mem="$TGAP_MEM_PER_TASK" \
  --time="$TGAP_ARRAY_TIME" \
  --export=ALL,TGAP_ROOT,TGAP_RESULTS,TGAP_ENV_SETUP \
  "$HERE/01_pergenome.sbatch")
echo "   stage 1 array job: $ARRAY_ID"

# --- stage 2: joint analysis, only if the array succeeds ----------------
JOINT_ID=$(sbatch "${SB[@]}" \
  --dependency=afterok:"$ARRAY_ID" \
  --cpus-per-task="$TGAP_JOINT_CPUS" \
  --mem="$TGAP_JOINT_MEM" \
  --time="$TGAP_JOINT_TIME" \
  --export=ALL,TGAP_ROOT,TGAP_RESULTS,TGAP_ENV_SETUP \
  "$HERE/02_joint.sbatch")
echo "   stage 2 joint job: $JOINT_ID (after $ARRAY_ID)"

cat <<EOF

Submitted. Monitor with:
  squeue -u \$USER
  tail -f logs/joint_${JOINT_ID}.out

If some array tasks fail, stage 2 will not start (afterok). Then:
  ./slurm/submit_all.sh --retry

Results land in:
  $TABLES/gap_scores.tsv
  $TABLES/outliers.tsv
  $TGAP_ROOT/figures/
EOF
