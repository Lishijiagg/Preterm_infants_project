# ==================================================================================================================
# Candidate intervention strain arm, formula milk medium.
#
#   Usage: Rscript simulate_arena_formula_pro.R <ID>
#
# Order of operations, shared by every arm of this study: the arena is created, the resident community is given its
# weights and placed, any introduced strains follow, and the medium is added last. Arena() and addOrg() both draw
# from the random number stream, so keeping this order identical across arms means that the resident community of a
# given subject is initialised identically in the control and in every intervention, and the paired comparison
# therefore isolates the intervention rather than the initialisation. The Bac objects of the introduced strains are
# built after the resident community has been placed, for the same reason.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript simulate_arena_formula_pro.R <ID>")
}

Ind = args[1]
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
Diet            = read.table("new_formula_diet.txt", sep = '\t')
ASV_GEM_map     = read.table('ASV_GEM_map_with_genus.txt', sep = '\t',
                             header = TRUE, row.names = 1)
cons_GEMs_list  = readRDS('formula_all_GEMs_needed.rds')
PRO_cons        = readRDS('formula_PRO_GEMs_needed.rds')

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
for (i in names(PRO_cons)) {
  add_bacs[[i]] = Bac(model = PRO_cons[[i]], limit_growth = TRUE, deathrate = 0.1,
                      minweight = runif(1, min = 0.2, max = 0.4),
                      maxweight = runif(1, min = 0.8, max = 1),
                      growtype = "exponential")
}
for (pro in names(PRO_cons)) {
  ind_arena = addOrg(object = ind_arena, specI = add_bacs[[pro]], amount = pro_amount)
}

# ---- Medium ------------------------------------------------------------------------------------------------------
ind_arena = add_medium_to_arena(ind_arena, Diet)

# ---- Run ---------------------------------------------------------------------------------------------------------
# Twelve time steps. Substrate depletion and spatial saturation of the arena are both reached by step 10 to 11.
cat("Running intervention strain simulation for ", Ind, " (Formula)\n", sep = '')
ind_eval = simEnv(ind_arena, time = 12, diffusion = TRUE)
out_dir = paste0("Ind_eval_results_pro_formula", Sys.getenv("OUT_SUFFIX", ""))
dir.create(out_dir, showWarnings = FALSE)
saveRDS(ind_eval, file.path(out_dir, paste0(Ind, "_eval_result_pro_formula.rds")))
cat("Finished ", Ind, " (Formula)\n", sep = '')
