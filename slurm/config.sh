# Cluster settings. Edit this file, then run slurm/submit_all.sh.
# Everything else reads from here, so no sbatch script needs editing.

# --- SLURM ---------------------------------------------------------------
export TGAP_PARTITION="${TGAP_PARTITION:-main}"
export TGAP_ACCOUNT="${TGAP_ACCOUNT:-}"       # set if your cluster requires -A

# Optional node exclusion list, e.g. "node1,node2". Empty lets SLURM place jobs anywhere.
export TGAP_EXCLUDE="${TGAP_EXCLUDE:-}"

# --- CPU budget ----------------------------------------------------------
# Total cores you may use at once, and the per-task width. This cluster allows
# 24 cores and requires an EVEN cpus-per-task.
#
# TGAP_CPUS_PER_TASK x TGAP_MAX_CONCURRENT must stay <= TGAP_TOTAL_CPUS, or SLURM
# simply queues the surplus and the wall-time estimate is wrong.
#
# Why 2 x 12 rather than 4 x 6: the per-genome long pole is tRNAscan-SE, whose
# Infernal search threads sub-linearly. Twelve genomes at two cores each finishes a
# batch sooner than six genomes at four. Raise the width only if single-genome
# latency matters more than throughput.
# NOTE ON THE LIMIT. The account cap is 32 cores across ALL of this user's jobs,
# including other projects. We budget 24 and leave 8 free so a co-running job is not
# starved. Raise TGAP_TOTAL_CPUS to 32 only after `squeue -u $USER` shows the queue
# is otherwise empty.
#
# The cap is NOT enforced by SLURM -- `sacctmgr show assoc` returns no GrpTRES or
# MaxTRES for this account, so nothing will stop an over-budget submission except
# the check below. That makes the check load-bearing rather than a convenience.
export TGAP_TOTAL_CPUS="${TGAP_TOTAL_CPUS:-24}"
export TGAP_CPUS_PER_TASK="${TGAP_CPUS_PER_TASK:-2}"   # must be even here
export TGAP_MAX_CONCURRENT="${TGAP_MAX_CONCURRENT:-12}"  # 2 x 12 = 24

# The joint stage is one job and runs after the array is done, so it may take the
# whole budget. Also even.
export TGAP_JOINT_CPUS="${TGAP_JOINT_CPUS:-24}"

# Stage 0 is network- and IO-bound; it needs almost no CPU.
export TGAP_SETUP_CPUS="${TGAP_SETUP_CPUS:-2}"
export TGAP_SETUP_MEM="${TGAP_SETUP_MEM:-8G}"
export TGAP_SETUP_TIME="${TGAP_SETUP_TIME:-12:00:00}"

# Compute nodes here have outbound network (verified), so stage 0 runs as a job.
# Set to 1 on a cluster that firewalls them.
export TGAP_SETUP_ON_LOGIN="${TGAP_SETUP_ON_LOGIN:-0}"

# --- memory --------------------------------------------------------------
# 256 GB available. 12 x 6 GB = 72 GB for the array, well inside it. Raise
# TGAP_MEM_PER_TASK if any tier-C/D genome gets OOM-killed.
export TGAP_MEM_PER_TASK="${TGAP_MEM_PER_TASK:-6G}"
export TGAP_JOINT_MEM="${TGAP_JOINT_MEM:-32G}"

# --- walltime ------------------------------------------------------------
export TGAP_ARRAY_TIME="02:00:00"     # per task, not for the whole array
export TGAP_JOINT_TIME="12:00:00"

# --- environment ---------------------------------------------------------
# How a compute node gets the `tgap` tools. Pick ONE and adjust.
#
#   conda:   source <path>/etc/profile.d/conda.sh && conda activate tgap
#   modules: module load hmmer blast infernal trnascan-se prodigal python
#
# Where miniconda lives. Keep the path in the environment, not
# hard-coded in a script, so the repo stays cluster-agnostic.
export TGAP_CONDA="${TGAP_CONDA:-$HOME/miniconda3}"
export TGAP_ENV_NAME="${TGAP_ENV_NAME:-tgap}"
export TGAP_ENV_SETUP="${TGAP_ENV_SETUP:-source \"$TGAP_CONDA/etc/profile.d/conda.sh\" && conda activate $TGAP_ENV_NAME}"

# --- paths ---------------------------------------------------------------
export TGAP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export TGAP_RESULTS="${TGAP_RESULTS:-$TGAP_ROOT/results}"
export TGAP_LOGS="${TGAP_LOGS:-$TGAP_ROOT/logs}"

# Scratch is much faster than the NFS home for the many small reads tRNAscan and
# hmmsearch do, and the home quota will not hold ~15 GB of assemblies anyway.
# Export this before sourcing, e.g. in ~/.bashrc or on the command line:
#   export TGAP_RESULTS=/path/to/scratch/tgap/results

mkdir -p "$TGAP_LOGS"

# --- sanity checks -------------------------------------------------------
tgap_check_cpus() {
  if [ $((TGAP_CPUS_PER_TASK % 2)) -ne 0 ]; then
    echo "ERROR: TGAP_CPUS_PER_TASK=$TGAP_CPUS_PER_TASK is odd; this cluster requires an even value" >&2
    return 1
  fi
  if [ $((TGAP_JOINT_CPUS % 2)) -ne 0 ]; then
    echo "ERROR: TGAP_JOINT_CPUS=$TGAP_JOINT_CPUS is odd" >&2
    return 1
  fi
  local used=$((TGAP_CPUS_PER_TASK * TGAP_MAX_CONCURRENT))
  if [ "$used" -gt "$TGAP_TOTAL_CPUS" ]; then
    echo "ERROR: ${TGAP_CPUS_PER_TASK} cpus x ${TGAP_MAX_CONCURRENT} concurrent = ${used} > ${TGAP_TOTAL_CPUS} allowed" >&2
    return 1
  fi
  if [ "$TGAP_JOINT_CPUS" -gt "$TGAP_TOTAL_CPUS" ]; then
    echo "ERROR: TGAP_JOINT_CPUS=$TGAP_JOINT_CPUS > TGAP_TOTAL_CPUS=$TGAP_TOTAL_CPUS" >&2
    return 1
  fi
  echo "cpu budget ok: ${TGAP_CPUS_PER_TASK} x ${TGAP_MAX_CONCURRENT} = ${used}/${TGAP_TOTAL_CPUS} cores"
}

# Warn if other jobs are already consuming the shared account cap.
tgap_check_queue() {
  local used
  used=$(squeue -u "$USER" -h -o "%C" 2>/dev/null | awk '{s+=$1} END{print s+0}')
  if [ "${used:-0}" -gt 0 ]; then
    echo "NOTE: ${used} core(s) already in use by your other jobs; this run wants $((TGAP_CPUS_PER_TASK * TGAP_MAX_CONCURRENT))." >&2
    echo "      Account cap is 32 across all jobs. Check: squeue -u $USER" >&2
  fi
}

sb_common() {
  local args=(--partition="$TGAP_PARTITION" --parsable)
  [ -n "$TGAP_ACCOUNT" ] && args+=(--account="$TGAP_ACCOUNT")
  [ -n "$TGAP_EXCLUDE" ] && args+=(--exclude="$TGAP_EXCLUDE")
  printf '%s\n' "${args[@]}"
}
