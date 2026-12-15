#!/bin/bash
#SBATCH --job-name=errbar
#SBATCH --output=logs_errbar/eb_%A_%a.out
#SBATCH --error=logs_errbar/eb_%A_%a.err
#SBATCH --array=1-10
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=23:00:00

# ==================================================================================================================
# Replicate runs of the intervention arms, used to put a dispersion estimate on the paired effect sizes.
#
# The baseline arms already carry five replicates. This wrapper reruns an intervention arm under the same seeds, so
# that the paired difference between the arm and the baseline can be computed once per seed and its spread read off
# directly, rather than argued from the order in which the scripts consume random numbers.
#
# Usage:  sbatch --array=1-10 simulate_array_errbar.slurm <arm> <diet> <rep>
#   arm   pro | supp | syn | hmo | hmo_pro
#   diet  breast | formula   (hmo and hmo_pro accept formula only, since those arms exist only under formula)
#   rep   1 | 2 | 3 | 4      (replicate 0 is the run already on disk)
#
# Set DRY_RUN=1 in the environment to print the resolved command and the environment it would run under, without
# starting a simulation. The subject list is id_list_reseed.txt, the same ten infants as the baseline replicates.
# ==================================================================================================================
set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$PWD}"
cd "$PROJECT_DIR"

export LD_LIBRARY_PATH=/zfs/omics/software/lib:$LD_LIBRARY_PATH

ARM="$1"
DIET="$2"
REP="$3"

case "$REP" in
  1|2|3|4) ;;
  *) echo "rep must be 1, 2, 3 or 4; replicate 0 is the run already on disk" >&2; exit 1 ;;
esac

export SEED_REP="$REP"
export OUT_SUFFIX="_s${REP}"

# The combined arm exists only at a supplementation target of 10, so the single agent supplementation arm is run at
# the same target. Any other value would compare arms that were not matched on dose.
export SUPP_TARGET=10

IDX="${SLURM_ARRAY_TASK_ID:-1}"
ID=$(sed -n "${IDX}p" id_list_reseed.txt)
if [ -z "$ID" ]; then
  echo "no subject at line ${IDX} of id_list_reseed.txt" >&2
  exit 1
fi

# Diet is passed to the supplementation and combined scripts with an initial capital, matching how those scripts
# read it, while the probiotic scripts carry the medium in their file name and take no diet argument.
case "$DIET" in
  breast)  DIET_CAP="Breast" ;;
  formula) DIET_CAP="Formula" ;;
  *) echo "diet must be breast or formula" >&2; exit 1 ;;
esac

case "$ARM" in
  pro)
    SCRIPT="simulate_arena_${DIET}_pro.R"
    ARGS="$ID"
    ;;
  supp)
    SCRIPT="simulate_arena_supp.R"
    ARGS="$ID $DIET_CAP"
    ;;
  syn)
    SCRIPT="simulate_arena_syn.R"
    ARGS="$ID $DIET_CAP"
    ;;
  hmo|hmo_pro)
    if [ "$DIET" != "formula" ]; then
      echo "the ${ARM} arm exists only under the formula condition" >&2
      exit 1
    fi
    SCRIPT="simulate_arena_hmo.R"
    ARGS="$ID $ARM"
    ;;
  *)
    echo "arm must be pro, supp, syn, hmo or hmo_pro" >&2
    exit 1
    ;;
esac

if [ ! -f "$SCRIPT" ]; then
  echo "missing script: $SCRIPT" >&2
  exit 1
fi

echo "Errbar: arm=${ARM} diet=${DIET} rep=${REP} id=${ID} script=${SCRIPT}"
echo "Errbar: SEED_REP=${SEED_REP} OUT_SUFFIX=${OUT_SUFFIX} SUPP_TARGET=${SUPP_TARGET}"
echo "Errbar: command=Rscript ${SCRIPT} ${ARGS}"

if [ "${DRY_RUN:-0}" = "1" ]; then
  echo "Errbar: dry run, nothing started"
  exit 0
fi

Rscript "$SCRIPT" $ARGS
