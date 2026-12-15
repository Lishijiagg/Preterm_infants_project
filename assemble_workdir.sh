#!/bin/bash
# ==================================================================================================================
# Assemble a flat working directory in which the scripts of this study run unchanged.
#
# The repository is arranged by purpose, which is convenient to read but is not the layout the scripts expect: they
# address their inputs by bare file name in the working directory, as they did on the cluster. This script lays the
# inputs and the scripts out in that arrangement.
#
#   Usage: bash assemble_workdir.sh [target]     default target: workdir
#
# Input tables and scripts are copied, so that re-running a script writes its outputs into the working directory and
# never back into the repository. The per-subject simulation output and the six model libraries are symlinked,
# because together they are 85 MB and are only ever read.
# ==================================================================================================================
set -e

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${1:-workdir}"
case "$WORK" in /*) ;; *) WORK="$PWD/$WORK" ;; esac

if [ ! -d "$REPO/scripts" ] || [ ! -d "$REPO/data" ]; then
  echo "Run this script from the repository that contains it." >&2
  exit 1
fi

mkdir -p "$WORK/sensitivity" "$WORK/logs"
cd "$WORK"

# ---- input tables ----
cp -f "$REPO"/data/features/*  .
cp -f "$REPO"/data/metadata/*  .
cp -f "$REPO"/data/mapping/*   .
cp -f "$REPO"/data/media/*     .
cp -f "$REPO"/data/id_lists/*  .

# ---- model objects ----
# The supplement metabolite objects are small and are rewritten by predict_supplements.R, so they are copied. The
# raw and constrained libraries are read only, so they are linked.
cp -f "$REPO"/data/derived/breast_supplement_mets.rds  .
cp -f "$REPO"/data/derived/formula_supplement_mets.rds .
for f in all_GEMs_raw all_PRO_GEMs_raw breast_all_GEMs_needed formula_all_GEMs_needed \
         breast_PRO_GEMs_needed formula_PRO_GEMs_needed; do
  ln -sfn "$REPO/data/derived/$f.rds" "$f.rds"
done

# ---- simulation output ----
for d in "$REPO"/results/extracted/extracted_*; do
  ln -sfn "$d" "$(basename "$d")"
done
for d in "$REPO"/results/supplement_pred/*; do
  ln -sfn "$d" "$(basename "$d")"
done

# ---- per-analysis outputs that later steps read ----
# build_sensitivity_tables.R reads the files of results/intermediate and results/sensitivity, and the flux envelope
# and uniqueness tables that sit with the supplementary tables.
cp -f "$REPO"/results/intermediate/*  .
cp -f "$REPO"/results/supplementary/* .
cp -f "$REPO"/results/sensitivity/*   sensitivity/

# ---- scripts ----
# scripts/superseded is left out on purpose: those scripts were replaced during the study and are kept for the
# record only.
for sub in simulation extraction analysis sensitivity tables; do
  cp -f "$REPO/scripts/$sub"/* .
done

# ---- report ----
echo "working directory: $WORK"
echo "  files:        $(find . -maxdepth 1 -type f | wc -l)"
echo "  symlinks:     $(find . -maxdepth 1 -type l | wc -l)"
echo "  sensitivity/: $(find sensitivity -type f | wc -l) files"
echo
echo "Set the model directories in the path block of major_script_revised.R, then run from this directory."
