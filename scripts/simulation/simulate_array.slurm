#!/bin/bash -i
# ==================================================================================================================
# Generic array submission for every simulation arm of this study.
#
# The arm is selected entirely through exported variables, so one template covers all of them:
#
#   ID_LIST       file holding one subject identifier per line
#   RSCRIPT       the simulate_arena_*.R script to run
#   ARG2          optional second argument: Breast, Formula, hmo or hmo_pro. Leave unset for the baseline and
#                 intervention strain arms, which take the subject identifier alone.
#   SUPP_TARGET   optional, read by simulate_arena_supp.R and simulate_arena_syn.R
#
# The log directory must exist before submission, because SLURM opens the output files before this script runs:
#
#   mkdir -p logs
#
# Examples
#
#   sbatch --job-name=base_breast --array=1-51 \
#          --export=ALL,ID_LIST=id_list_all.txt,RSCRIPT=simulate_arena_breast.R \
#          simulate_array.slurm
#
#   sbatch --job-name=pro_formula --array=1-40 \
#          --export=ALL,ID_LIST=id_list_preterm.txt,RSCRIPT=simulate_arena_formula_pro.R \
#          simulate_array.slurm
#
#   for d in 1.0 10 100; do
#     sbatch --job-name=supp_breast_d${d} --array=1-40 \
#            --export=ALL,ID_LIST=id_list_preterm.txt,RSCRIPT=simulate_arena_supp.R,ARG2=Breast,SUPP_TARGET=${d} \
#            simulate_array.slurm
#   done
#
#   sbatch --job-name=hmo_pro_formula --array=1-40 \
#          --export=ALL,ID_LIST=id_list_preterm.txt,RSCRIPT=simulate_arena_hmo.R,ARG2=hmo_pro \
#          simulate_array.slurm
#
# Add %N to the array specification to throttle concurrency while testing, for example --array=1-51%10.
# ==================================================================================================================
#SBATCH --job-name=sli_sim
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=12:00:00

set -u

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"

# Site-specific: location of the glpk shared libraries on the UvA omics cluster. Replace with the equivalent path
# on another system, or remove if glpk is already on the loader path.
export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

# If R needs to be loaded explicitly on the compute nodes, uncomment and set the module name.
# module load R/4.3.2

if [ ! -f "$ID_LIST" ]; then
  echo "ID list not found: $ID_LIST" >&2
  exit 1
fi

ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$ID_LIST")
if [ -z "$ID" ]; then
  echo "No identifier on line ${SLURM_ARRAY_TASK_ID} of ${ID_LIST}" >&2
  exit 1
fi

ARG2="${ARG2:-}"

echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} id=${ID} script=${RSCRIPT} arg2=${ARG2:-none} supp_target=${SUPP_TARGET:-none}"

if [ -n "$ARG2" ]; then
  Rscript "$RSCRIPT" "$ID" "$ARG2"
else
  Rscript "$RSCRIPT" "$ID"
fi
