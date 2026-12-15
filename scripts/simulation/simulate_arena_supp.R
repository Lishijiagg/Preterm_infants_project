# ==================================================================================================================
# Personalised nutrient supplementation arm.
#
#   Usage: SUPP_TARGET=<mM> Rscript simulate_arena_supp.R <ID> <Breast|Formula>
#
# Every substrate identified as growth-limiting for this subject is brought to SUPP_TARGET, whether or not it is
# already present in the medium. The earlier implementation added only the substrates absent from the medium, which
# under the breast milk medium left every predicted substrate unchanged for 31 of the 40 subjects.
#
# SUPP_TARGET is the medium concentration before host absorption, so a supplemented substrate passes through the
# absorption rule like any other digestible nutrient and reaches the community at SUPP_TARGET / 20. Running the arm
# at several values of SUPP_TARGET gives a dose response rather than a single point.
#
# Order of operations, shared by every arm of this study: the arena is created, the resident community is given its
# weights and placed, any introduced strains follow, and the medium is added last. Arena() and addOrg() both draw
# from the random number stream, so keeping this order identical across arms means that the resident community of a
# given subject is initialised identically in the control and in every intervention.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: SUPP_TARGET=<mM> Rscript simulate_arena_supp.R <ID> <Breast|Formula>")
}

Ind  = args[1]
Diet = args[2]
if (!Diet %in% c('Breast', 'Formula')) stop("Diet must be Breast or Formula")

source("/home/sli/personal/sli/New_BacArena_project/subject_seed.R")
set.seed(subject_seed(Ind))

library(BacArena)
library(stringr)
source("/home/sli/personal/sli/New_BacArena_project/solver_limits.R")

setwd("~/personal/sli/New_BacArena_project/")
source("medium_helpers.R")

supp_target = as.numeric(Sys.getenv("SUPP_TARGET", unset = "1.0"))
if (is.na(supp_target) || supp_target <= 0) stop("SUPP_TARGET must be a positive number")
diet_lc = tolower(Diet)

meta            = read.table("metadata.tsv", header = TRUE, row.names = 1, sep = '\t')
all_amount_data = read.table('all_amount_data.txt', sep = '\t', check.names = FALSE)
ASV_GEM_map     = read.table('ASV_GEM_map_with_genus.txt', sep = '\t',
                             header = TRUE, row.names = 1)
GEMs_data_list  = readRDS('all_GEMs_raw.rds')
mets_used       = readRDS(paste0(diet_lc, '_supplement_mets.rds'))

# ---- Personalised medium -----------------------------------------------------------------------------------------
base_medium = read.table(paste0("new_", diet_lc, "_diet.txt"), sep = '\t')
Ind_medium  = build_supplemented_medium(base_medium, mets_used[[Ind]], supp_target)
report_supplement(Ind_medium, Ind, " ", Diet, " (target ", supp_target, " mM)")

# ---- Constrain every model with this subject's medium ------------------------------------------------------------
GEMs_constraint = function(GEMs_list, diet) {
  cons = list()
  for (i in names(GEMs_list)) {
    diet_ex  = as.character(diet[, 1])
    diet_val = as.numeric(diet[, 2])
    reaction_v = grep(pattern = 'EX_', GEMs_list[[i]]@react_id, value = TRUE, fixed = TRUE)
    diet_pos = which(diet_ex %in% reaction_v, arr.ind = TRUE)
    diet_ex  = diet_ex[diet_pos]
    diet_val = -1 * diet_val[diet_pos]
    diet_val[abs(diet_val) > 1000] = -1000
    m = changeBounds(model = GEMs_list[[i]], lb = rep(0, length(reaction_v)),
                     ub = rep(1000, length(reaction_v)), react = reaction_v)
    m = changeBounds(model = m, lb = diet_val,
                     ub = rep(1000, length(diet_val)), react = diet_ex)
    cons[[i]] = m
  }
  cons
}
cons_GEMs_list = GEMs_constraint(GEMs_data_list, Ind_medium)

temp_meta        = subset(meta, ID == Ind)
temp_GEMs_amount = all_amount_data[rownames(temp_meta)]
temp_GEMs_amount = temp_GEMs_amount[temp_GEMs_amount != 0, , drop = FALSE]

# ---- Arena -------------------------------------------------------------------------------------------------------
ind_arena = Arena(n = 100, m = 100)

# ---- Resident community ------------------------------------------------------------------------------------------
add_bacs = list()
for (i in names(cons_GEMs_list)) {
  add_bacs[[i]] = Bac(model = cons_GEMs_list[[i]], limit_growth = TRUE, deathrate = 0.1,
                      minweight = runif(1, min = 0.2, max = 0.4),
                      maxweight = runif(1, min = 0.8, max = 1),
                      growtype = "exponential")
}

for (asv in rownames(temp_GEMs_amount)) {
  temp_GEM_input = ASV_GEM_map[ASV_GEM_map$ASV_ID == asv, ]$renamed_gem
  if (length(temp_GEM_input) != 1 || is.null(add_bacs[[temp_GEM_input]])) {
    stop("GEM not found for ", asv)
  }
  ind_arena = addOrg(object = ind_arena, specI = add_bacs[[temp_GEM_input]],
                     amount = temp_GEMs_amount[asv, ])
}

# ---- Medium ------------------------------------------------------------------------------------------------------
ind_arena = add_medium_to_arena(ind_arena, Ind_medium)

# ---- Run ---------------------------------------------------------------------------------------------------------
# Twelve time steps. Substrate depletion and spatial saturation of the arena are both reached by step 10 to 11.
cat("Running supplement simulation for ", Ind, " (", Diet, ", target ", supp_target, " mM)\n", sep = '')
ind_eval = simEnv(ind_arena, time = 12, diffusion = TRUE)
out_dir = paste0("Ind_eval_results_supp_", diet_lc, "_d", supp_target, Sys.getenv("OUT_SUFFIX", ""))
dir.create(out_dir, showWarnings = FALSE)
saveRDS(ind_eval, file.path(out_dir, paste0(Ind, "_eval_result_supp_", diet_lc, ".rds")))
cat("Finished ", Ind, " (", Diet, ", target ", supp_target, " mM)\n", sep = '')
