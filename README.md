# Personalized community metabolic modelling of the preterm infant gut

Code, inputs and simulation output for the study *Personalized community metabolic modelling localizes metabolic
bottlenecks and tests substrate-strain matching in the preterm infant gut*.

Personalized communities were assembled for 51 infants (11 Term, 20 S-Preterm, 20 N-Preterm) from 16S amplicon
profiles, mapped onto 191 genome-scale metabolic models covering 54 genera, and simulated in BacArena on a
100 x 100 grid for 12 hours under two nutrient conditions, a breast milk medium and a formula medium with and
without human milk oligosaccharides. Fluxes were solved by plain flux balance analysis. Downstream analysis covers
fermentation products, HMO utilization, two intervention strategies and six sensitivity analyses.

## Layout

```
data/           inputs
  features/       ASV abundance tables and taxonomy
  metadata/       per-infant metadata used by the analysis
  mapping/        ASV to model assignment
  media/          the three nutrient media as flux bound tables
  id_lists/       subject and model identifier lists
  derived/        raw and medium-constrained model libraries, supplement metabolite objects
scripts/        code
  simulation/     BacArena simulations
  extraction/     extraction of fluxes and abundances from the simulation output
  analysis/       all downstream analysis, figures and main tables
  sensitivity/    the six sensitivity analyses
  tables/         assembly of the sensitivity and flux envelope tables
  superseded/     earlier versions, kept for the record and not used
results/        output
  extracted/        per-subject extracted simulation output, 60 directories
  supplement_pred/  predicted supplementation profiles
  intermediate/     tables that later analysis steps read
  supplementary/    the supplementary table text files
  sensitivity/      sensitivity analysis output
assemble_workdir.sh
sessionInfo.txt
```

## Running the code

The repository is arranged by purpose. The scripts address their inputs by bare file name in a single working
directory, as they did on the cluster, so a flat working directory has to be assembled first:

```
bash assemble_workdir.sh workdir
cd workdir
```

Input tables and scripts are copied, so re-running a script writes its output into the working directory and never
back into the repository. The per-subject extracted output and the large model libraries are symlinked, because
together they are 85 MB and are only ever read.

Two things have to be supplied locally:

1. The AGORA2 model library and the HMO-extended library of Shaaban et al. The repository carries the assembled and
   constrained model objects in `data/derived/`, which is enough for every downstream step, but not the original
   libraries.
2. The three model directories in the path block at the head of `scripts/analysis/major_script_revised.R`. That
   block also sets `setwd()` and `.libPaths()` to the paths of the cluster on which the study was run.

`sessionInfo.txt` records the R version and the versions of the 20 packages the analysis loads, BacArena 1.8.2 among
them.

## Pipeline

The work runs in three stages.

**Simulation.** `scripts/simulation/` builds an `Arena` for each infant from the inoculum table and the constrained
model objects and calls `simEnv`. Each run writes a per-subject directory of raw BacArena objects. Those directories
are several gigabytes and are not in the repository.

**Extraction.** `scripts/extraction/` reads the raw objects and writes per-subject tables of population size, flux
and substrate depletion into `results/extracted/`. These are in the repository, so every downstream step can be
re-run without repeating the simulations.

**Analysis.** `scripts/analysis/major_script_revised.R` carries the whole downstream analysis in nine parts, from
the extracted output through the figures and the main supplementary tables. `predict_supplements.R` predicts the
supplementation profiles and rewrites the two supplement metabolite objects, so it runs before the simulations of
the supplemented arm. The remaining scripts in that directory each cover one question of their own:
`synergy_supplement_strain.R`, `dose_response.R`, `butyrate_attribution.R`, `butyrate_pathway_check.R`,
`decrease_mechanism.R`, `nitrogen_source_test.R` and `recount_figure2.R`. `scripts/sensitivity/` and
`scripts/tables/` produce the sensitivity analyses and assemble their tables.

The three stages are sequential and the first one cannot be reproduced from the repository alone. Starting at the
extraction stage requires the raw simulation output; starting at the analysis stage requires only what is here.

## Known discrepancies between the output files and the published tables

Five points where a file in `results/` does not match the corresponding table of the Supplementary Tables workbook.
The workbook is the reported version in each case.

1. The fraction columns of the `Table_S31` output file hold one ten-thousandth of the value reported in the
   workbook, the grid holding 10,000 positions.
2. Table S27 in the workbook is a hand-rebuilt version with one row per ASV and alternative model pair, 30 rows in
   all. The script regenerates the earlier 6-row form.
3. `Supplementary_Table_S22.txt` and `Supplementary_Table_S22b.txt` are left over from an earlier run that solved
   for minimal total flux. The simulations reported in the manuscript solve plain flux balance analysis, so these
   two files cannot be used, as `scripts/sensitivity/rebuild_envelope_tables.R` records in its header.
4. The output file names carry the table numbers of an earlier draft. The supplementary tables were renumbered
   while the manuscript was revised, so a file name and the final table number do not always agree.
5. The blood culture pairing analysis in the analysis script is exploratory and is not a reported result.

## Two notes on the contents

The constrained model objects for the formula milk medium date from August and those for the breast milk medium from
October. The oligosaccharide exemption changed only the breast milk and the formula plus HMO media, so the plain
formula medium and the objects constrained to it were not rebuilt. Both objects hold the same 191 models with the
same reaction content, and their bounds match the media files in the repository.

`scripts/superseded/` holds script versions that were replaced during the study. They are kept so that the history
of the analysis can be followed and are left out of the assembled working directory. One of them applied a seed
offset to two subjects, which breaks the correspondence between the seed and the subject described in the Methods.
The current versions in the five active script directories are the ones that produced the reported results.
