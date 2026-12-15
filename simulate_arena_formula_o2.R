# ==================================================================================================================
# Baseline arm, formula milk medium.
#
#   Usage: Rscript simulate_arena_formula.R <ID>
#
# Order of operations, shared by every arm of this study: the arena is created, the resident community is given its
# weights and placed, any introduced strains follow, and the medium is added last. Arena() and addOrg() both draw
# from the random number stream, so keeping this order identical across arms means that the resident community of a
# given subject is initialised identically in the control and in every intervention, and the paired comparison
# therefore isolates the intervention rather than the initialisation.
#
# The formula medium carries no oligosaccharides, so the oligosaccharide exemption applied by add_medium_to_arena
# has no effect here and this arm returns the same result as the earlier implementation.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript simulate_arena_formula.R <ID>")
}

Ind = args[1]
source("/home/sli/personal/sli/New_BacArena_project/subject_seed.R")
set.seed(subject_seed(Ind))

library(BacArena)
library(stringr)
source("/home/sli/personal/sli/New_BacArena_project/solver_limits.R")

setwd("~/personal/sli/New_BacArena_project/")
source("medium_helpers.R")

meta            = read.table("metadata.tsv", header = TRUE, row.names = 1, sep = '\t')
all_amount_data = read.table(Sys.getenv("AMOUNT_FILE", "all_amount_data.txt"), sep = '\t', check.names = FALSE)
Diet            = read.table("new_formula_diet.txt", sep = '\t')
ASV_GEM_map     = read.table('ASV_GEM_map_with_genus.txt', sep = '\t',
                             header = TRUE, row.names = 1)
cons_GEMs_list  = readRDS('formula_all_GEMs_needed.rds')

temp_meta        = subset(meta, ID == Ind)
temp_GEMs_amount = all_amount_data[rownames(temp_meta)]
temp_GEMs_amount = temp_GEMs_amount[temp_GEMs_amount != 0, , drop = FALSE]

# ---- Arena -------------------------------------------------------------------------------------------------------
arena_n   = as.integer(Sys.getenv("ARENA_N", "100"))
ind_arena = Arena(n = arena_n, m = arena_n)
cat("Config: amount_file=", Sys.getenv("AMOUNT_FILE", "all_amount_data.txt"), "  arena_n=", arena_n, "  initial_cells=", sum(temp_GEMs_amount[, 1]), "\n", sep = "")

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
o2_level   = Sys.getenv("O2_LEVEL", "")
o2_exempt  = Sys.getenv("O2_EXEMPT", "0") == "1"
exempt_set = if (o2_exempt) c(hmo_exempt, "EX_o2(e)") else hmo_exempt
if (nzchar(o2_level)) Diet[Diet[, 1] == "EX_o2(e)", 2] = as.numeric(o2_level)
cat("Config: o2_level=", if (nzchar(o2_level)) o2_level else "default", "  o2_exempt=", o2_exempt, "\n", sep = "")
ind_arena = add_medium_to_arena(ind_arena, Diet, exempt = exempt_set)

# ---- Run ---------------------------------------------------------------------------------------------------------
# Twelve time steps. Substrate depletion and spatial saturation of the arena are both reached by step 10 to 11.
cat("Running baseline simulation for ", Ind, " (Formula)\n", sep = '')
ind_eval = simEnv(ind_arena, time = 12, diffusion = TRUE)
out_dir = paste0("Ind_eval_results_no_treat_formula", Sys.getenv("OUT_SUFFIX", ""))
dir.create(out_dir, showWarnings = FALSE)
saveRDS(ind_eval, file.path(out_dir, paste0(Ind, "_eval_result_formula.rds")))
cat("Finished ", Ind, " (Formula)\n", sep = '')
