# ==================================================================================================================
# Human milk oligosaccharide arm: the formula medium supplemented with the thirteen oligosaccharide exchange
# reactions of the breast milk medium, with or without the seven candidate intervention strains. Together with the
# formula and formula plus strain runs these form a 2 x 2 design in which the prebiotic and the strains able to use
# it can be tested for synergy.
#
#   Usage: Rscript simulate_arena_hmo.R <ID> <hmo|hmo_pro>
#
# Order of operations, shared by every arm of this study: the arena is created, the resident community is given its
# weights and placed, any introduced strains follow, and the medium is added last. Arena() and addOrg() both draw
# from the random number stream, so keeping this order identical across arms means that the resident community of a
# given subject is initialised identically in the control and in every intervention. The Bac objects of the
# introduced strains are built after the resident community has been placed, for the same reason.
#
# The seed is a single rule with no exceptions, so the paired comparison with the corresponding control simulation
# is seed matched for every subject in every arm. Subjects whose arena saturates early need more wall time rather
# than a different seed: each time step solves one linear programme per occupied grid cell, so a community that
# fills the arena by step three spends nine steps at full load.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript simulate_arena_hmo.R <ID> <hmo|hmo_pro>")
}

Ind = args[1]
Arm = args[2]
if (!Arm %in% c('hmo', 'hmo_pro')) stop("Arm must be hmo or hmo_pro")

source("/home/sli/personal/sli/New_BacArena_project/subject_seed.R")
set.seed(subject_seed(Ind))

library(BacArena)
library(stringr)
source("/home/sli/personal/sli/New_BacArena_project/solver_limits.R")

setwd("~/personal/sli/New_BacArena_project/")
source("medium_helpers.R")

pro_amount = 10

meta            = read.table("metadata.tsv", header = TRUE, row.names = 1, sep = '\t')
all_amount_data = read.table('all_amount_data.txt', sep = '\t', check.names = FALSE)
ASV_GEM_map     = read.table('ASV_GEM_map_with_genus.txt', sep = '\t',
                             header = TRUE, row.names = 1)
GEMs_data_list  = readRDS('all_GEMs_raw.rds')
Ind_medium      = read.table("new_formula_hmo_diet.txt", sep = '\t')

# ---- Constrain the resident community and the introduced strains with this medium --------------------------------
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

cons_PRO_list = list()
if (Arm == 'hmo_pro') {
  PRO_GEMs_raw  = readRDS('all_PRO_GEMs_raw.rds')
  cons_PRO_list = GEMs_constraint(PRO_GEMs_raw, Ind_medium)
}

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

# ---- Introduced strains ------------------------------------------------------------------------------------------
if (Arm == 'hmo_pro') {
  for (i in names(cons_PRO_list)) {
    add_bacs[[i]] = Bac(model = cons_PRO_list[[i]], limit_growth = TRUE, deathrate = 0.1,
                        minweight = runif(1, min = 0.2, max = 0.4),
                        maxweight = runif(1, min = 0.8, max = 1),
                        growtype = "exponential")
  }
  for (pro in names(cons_PRO_list)) {
    ind_arena = addOrg(object = ind_arena, specI = add_bacs[[pro]], amount = pro_amount)
  }
}

# ---- Medium ------------------------------------------------------------------------------------------------------
# The thirteen oligosaccharide exchange reactions transferred onto the formula medium are handled by
# add_medium_to_arena: the twelve intact oligosaccharides are exempt from the host absorption rule, free L-fucose
# is not.
ind_arena = add_medium_to_arena(ind_arena, Ind_medium)

# ---- Run ---------------------------------------------------------------------------------------------------------
# Twelve time steps. Substrate depletion and spatial saturation of the arena are both reached by step 10 to 11.
cat("Running ", Arm, " simulation for ", Ind, "\n", sep = '')
ind_eval = simEnv(ind_arena, time = 12, diffusion = TRUE)
out_dir = paste0("Ind_eval_results_", Arm, "_formula", Sys.getenv("OUT_SUFFIX", ""))
dir.create(out_dir, showWarnings = FALSE)
saveRDS(ind_eval, file.path(out_dir, paste0(Ind, "_eval_result_", Arm, "_formula.rds")))
cat("Finished ", Ind, " (", Arm, ")\n", sep = '')
