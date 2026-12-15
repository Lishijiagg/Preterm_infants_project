#!/bin/bash -i
#SBATCH --job-name=o2_arm
#SBATCH --output=logs_o2/o2_%A_%a.out
#SBATCH --error=logs_o2/o2_%A_%a.err
#SBATCH --array=1-51%8
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=48:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"

export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

# Usage: sbatch simulate_array_o2.slurm <breast|formula> <o2 concentration in mM>
#   sbatch simulate_array_o2.slurm breast 0.01
# Oxygen is exempt from the host absorption rule in this arm, so the value given is the
# concentration reaching the arena. The community size is left at its default.
DIET=$1
LEVEL=$2

case "$DIET" in
  breast|formula) ;;
  *) echo "First argument must be breast or formula" >&2; exit 1 ;;
esac

export O2_EXEMPT=1
export O2_LEVEL="$LEVEL"
export OUT_SUFFIX="_o2_${LEVEL}"

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" id_list.txt)
if [ -z "$ID" ]; then
  echo "No identifier on line ${SLURM_ARRAY_TASK_ID} of id_list.txt" >&2
  exit 1
fi

echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} id=${ID} diet=${DIET} o2=${LEVEL}"

Rscript "simulate_arena_${DIET}_o2.R" "$ID"
