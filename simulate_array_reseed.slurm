#!/bin/bash -i
#SBATCH --job-name=reseed
#SBATCH --output=logs_reseed/rs_%A_%a.out
#SBATCH --error=logs_reseed/rs_%A_%a.err
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=23:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"

export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

# Usage: sbatch simulate_array_reseed.slurm <breast|formula> <seed replicate>
#   sbatch simulate_array_reseed.slurm breast 1
# Only the seed changes. The published runs are replicate zero, so replicates one to four give five in total.
DIET=$1
REP=$2

case "$DIET" in
  breast|formula) ;;
  *) echo "First argument must be breast or formula" >&2; exit 1 ;;
esac

export SEED_REP="$REP"
export OUT_SUFFIX="_s${REP}"

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" id_list_reseed.txt)
if [ -z "$ID" ]; then
  echo "No identifier on line ${SLURM_ARRAY_TASK_ID} of id_list_reseed.txt" >&2
  exit 1
fi

echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} id=${ID} diet=${DIET} seed_rep=${REP}"

Rscript "simulate_arena_${DIET}.R" "$ID"
