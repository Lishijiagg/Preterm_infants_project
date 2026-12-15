#!/bin/bash -i
#SBATCH --job-name=sli_extract
#SBATCH --output=logs_extract/ext_%A_%a.out
#SBATCH --error=logs_extract/ext_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"
# Site-specific: location of the glpk shared libraries on the UvA omics cluster.
# Replace with the equivalent path on your system, or remove if glpk is already on the loader path.
export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

# The condition is passed on the command line so that one script covers every batch:
#   sbatch --array=1-51 extract_eval.slurm no_treat_breast
#   sbatch --array=1-40 extract_eval.slurm pro_breast
#   sbatch --array=1-40 extract_eval.slurm supp_breast_d1
#
# The supplementation and combined arms carry a dose suffix, which is part of the directory name. Note that
# SUPP_TARGET=1.0 produces the directory suffix _d1, because as.numeric("1.0") is 1.
#
# Run merge_mediac.R once for each condition after its array has finished:
#   Rscript merge_mediac.R supp_breast_d1
COND=$1
if [ -z "$COND" ]; then
  echo "Usage: sbatch --array=<range> extract_eval.slurm <condition>" >&2
  exit 1
fi

# The untreated runs cover all 51 subjects, the intervention runs only the 40 preterm infants
case "$COND" in
  *_s[0-9]*)  LIST=id_list_reseed.txt ;;
  no_treat_*) LIST=id_list.txt ;;
  *)          LIST=id_list_preterm.txt ;;
esac

if [ ! -f "$LIST" ]; then
  echo "ID list not found: $LIST" >&2
  exit 1
fi

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
if [ -z "$ID" ]; then
  echo "No identifier on line ${SLURM_ARRAY_TASK_ID} of ${LIST}" >&2
  exit 1
fi

echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} id=${ID} cond=${COND}"

Rscript extract_eval.R "$ID" "$COND"
