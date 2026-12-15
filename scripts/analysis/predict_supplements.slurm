#!/bin/bash -i
#SBATCH --job-name=sli_predict
#SBATCH --output=logs_supplement/supp_%A_%a.out
#SBATCH --error=logs_supplement/supp_%A_%a.err
#SBATCH --array=1-40
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"
# Site-specific: location of the glpk shared libraries on the UvA omics cluster.
# Replace with the equivalent path on your system, or remove if glpk is already on the loader path.
export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

# Both diets are handled inside predict_supplements.R, so one task covers one subject under both media. The breast
# baseline is read first, so a missing breast baseline makes the whole task fail before the formula half runs.
#
# The log directory must exist before submission, because SLURM opens the output files before this script runs:
#   mkdir -p logs_supplement

LIST=id_list_preterm.txt
if [ ! -f "$LIST" ]; then
  echo "ID list not found: $LIST" >&2
  exit 1
fi

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
if [ -z "$ID" ]; then
  echo "No identifier on line ${SLURM_ARRAY_TASK_ID} of ${LIST}" >&2
  exit 1
fi

echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} id=${ID}"

Rscript predict_supplements.R "$ID"
