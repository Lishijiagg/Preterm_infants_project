#!/bin/bash -i
#SBATCH --job-name=base5k_formula
#SBATCH --output=logs_formula_n5000/sim_%A_%a.out
#SBATCH --error=logs_formula_n5000/sim_%A_%a.err
#SBATCH --array=1-51%16
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=48:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"

export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

export AMOUNT_FILE=all_amount_data_5000.txt
export ARENA_N=100
export OUT_SUFFIX=_n5000

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" id_list.txt)
if [ -z "$ID" ]; then
  echo "Empty ID for array index ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

Rscript simulate_arena_formula.R "$ID"
