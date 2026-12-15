# ================================================================================================================== #
# Reduce one simulation result to the quantities the analysis needs.
#
# A single Eval object holds the full state of every arena grid cell at every time step and occupies a few hundred
# megabytes on disk, and several times that once loaded, so the objects are not held in memory together. This
# script reads one object, extracts four small tables from it, writes them out and exits. The analysis script then
# works from the extracted tables alone and never touches the original objects again.
#
# Only the exchange reactions actually present in an arena are requested: the formula medium carries no HMO, and in
# communities where no organism holds the corresponding exchange reaction the substance is absent from the media
# vector altogether, which would otherwise abort the extraction.
#
#   Usage: Rscript extract_eval.R <ID> <condition>
#   where condition is the output directory suffix of the simulation arm: no_treat_breast, no_treat_formula,
#   pro_breast, pro_formula, hmo_formula, hmo_pro_formula, or a dose-suffixed supplementation or combined arm such
#   as supp_breast_d1, supp_formula_d10, syn_breast_d100
#
# The dose suffix is part of the directory name but not of the file name inside it, so it is stripped before the
# file name is built.
# ================================================================================================================== #
.libPaths("/home/sli/personal/sli/R_libs/4.3")
# A community size suffix such as _n5000, and an oxygen level suffix such as _o2_0.01, are part of the
# directory name but not of the file name inside it, so both are stripped alongside the dose suffix.
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript extract_eval.R <ID> <condition>")
}
Ind = args[1]
Cond = args[2]
suppressPackageStartupMessages({
  library(BacArena)
  library(dplyr)
  library(tidyr)
})

setwd("~/personal/sli/New_BacArena_project/")

scfas = c("EX_ac(e)","EX_ppa(e)","EX_succ(e)","EX_lac_D(e)","EX_lac_L(e)","EX_for(e)","EX_but(e)")
# Eight of the thirteen oligosaccharide exchanges carried by the breast medium are extracted: the six most
# frequently reported HMOs plus two further fucosylated species for which the model library provides comparable
# coverage (22 and 24 of the 191 modelled strains). The remaining five are represented by three or fewer models,
# or, in the case of free fucose, are degradation products rather than intact oligosaccharides.
hmo_reactions = c("2'-FL"  = "EX_2fuclac(e)",     "3'-FL"  = "EX_3fuclac(e)",
                  "DFL"    = "EX_dfuclac(e)",     "LDFT"   = "EX_lacdfucttr(e)",
                  "LNT"    = "EX_lacnttr(e)",     "LNnT"   = "EX_lacnnttr(e)",
                  "6'-SL"  = "EX_6slac(e)",       "3'-SL"  = "EX_3slac(e)")
flux_floor = 1e-9   # fluxes below this are numerical residue and are dropped to keep the tables small

# The file name suffix differs from the directory name for the untreated runs, and the dose suffix of the
# supplementation and combined arms appears in the directory name only
suffix = sub("^no_treat_", "", Cond)
suffix = sub("_s[0-9]+$", "", suffix)
suffix = sub("_d[0-9.]+$", "", suffix)
suffix = sub("_n[0-9]+$", "", suffix)
suffix = sub("_o2_[0-9.]+$", "", suffix)
suffix = sub("_s[0-9]+$", "", suffix)
eval_file = file.path(paste0("Ind_eval_results_", Cond),
                      paste0(Ind, "_eval_result_", suffix, ".rds"))
if (!file.exists(eval_file)) stop("Missing: ", eval_file)

cat("Reading ", eval_file, "\n", sep = '')
e = readRDS(eval_file)

empty_sub = data.frame(sub = character(0), time = numeric(0), value = numeric(0),
                       ID = character(0), stringsAsFactors = FALSE)

# ---- 1. SCFA concentration at the final time step -----------------------------------------------------------------
scfa_present = intersect(scfas, e@mediac)
scfa_end = if (length(scfa_present) > 0) {
  plotSubCurve(e, mediac = scfa_present, ret_data = TRUE, unit = 'mM', useNames = TRUE) %>%
    subset(., time == max(time)) %>%
    select(sub, value) %>%
    mutate(ID = Ind)
} else {
  data.frame(sub = character(0), value = numeric(0), ID = character(0),
             stringsAsFactors = FALSE)
}

# ---- 2. HMO concentration over the whole simulation ---------------------------------------------------------------
hmo_present = intersect(unname(hmo_reactions), e@mediac)
hmo_curve = if (length(hmo_present) > 0) {
  plotSubCurve(e, mediac = hmo_present, ret_data = TRUE, unit = 'mM', useNames = TRUE) %>%
    select(sub, time, value) %>%
    mutate(ID = Ind)
} else {
  empty_sub
}

# ---- 3. Growth curve of every organism ----------------------------------------------------------------------------
growth = plotGrowthCurve(simlist = e, use_biomass = FALSE, ret_data = TRUE) %>%
  select(species, time, value) %>%
  mutate(ID = Ind)

# ---- 4. Exchange flux of every organism, for the fermentation products and the oligosaccharides --------------------
# Both sets are taken in one call so that the same table supports the producer attribution of the fermentation
# products and the question of which taxa actually consume the HMOs. Positive values are secretion and negative
# values uptake, so the oligosaccharide rows are read as uptake.
flux_reactions = intersect(c(scfas, unname(hmo_reactions)), e@mediac)
flux = if (length(flux_reactions) > 0) {
  plotReaActivity(simlist = e, reactions = flux_reactions, ret_data = TRUE) %>%
    filter(abs(mflux) > flux_floor) %>%
    select(spec, rea, time, mflux) %>%
    mutate(ID = Ind)
} else {
  data.frame(spec = character(0), rea = character(0), time = numeric(0),
             mflux = numeric(0), ID = character(0), stringsAsFactors = FALSE)
}

out = list(scfa_end = scfa_end, hmo_curve = hmo_curve, growth = growth, flux = flux)

out_dir = paste0("extracted_", Cond)
dir.create(out_dir, showWarnings = FALSE)

# Each task writes its own media vector under its own name, so concurrent array tasks never collide on a shared
# file. The union across tasks is assembled afterwards by merge_mediac.R, which is also the correct quantity to
# keep: the media vector of one subject can miss a substance whose exchange reaction no organism of that community
# carries, so the longest single vector is not necessarily the complete one.
saveRDS(e@mediac, file.path(out_dir, paste0("_mediac_", Ind, ".rds")))

rm(e); gc(verbose = FALSE)
saveRDS(out, file.path(out_dir, paste0(Ind, ".rds")))
cat("Finished ", Ind, " ", Cond, ": ",
    nrow(scfa_end), " SCFA rows, ", nrow(hmo_curve), " HMO rows, ",
    nrow(growth), " growth rows, ", nrow(flux), " flux rows\n", sep = '')
