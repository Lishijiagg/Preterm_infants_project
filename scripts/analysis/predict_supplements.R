# ==================================================================================================================
# Prediction of the growth-limiting metabolites of the short chain fatty acid producing members of each subject's
# community.
#
#   Usage: Rscript predict_supplements.R <ID>
#
# Both diets are handled in a single job. For every member of the resident community that carries net positive flux
# through at least one short chain fatty acid exchange reaction in the corresponding baseline simulation, the
# exchange reactions whose relaxation would raise the biomass objective are identified from their reduced costs and
# written out as that subject's candidate supplement set.
#
# Four properties of this screen are deliberate and are reported alongside the results.
#
#   1. Medium concentrations are converted with arena_concentration before they are used as uptake bounds, so that
#      the screen sees the substrate availability of the simulated arena rather than the pre-absorption medium. The
#      twelve intact oligosaccharides are exempt from the host absorption rule, free L-fucose is not.
#   2. A limiting reaction is relaxed to a lower bound of -1000, so the screen asks which metabolites limit growth
#      in principle, not which ones are effective at a physiological dose. The dose response is answered separately
#      by the supplementation arms, which test 1, 10 and 100 mM.
#   3. The screen is a single model flux balance analysis. Community interactions, substrate depletion by the
#      community and cross feeding are not represented in it.
#   4. Reactions whose substance varies over the course of the baseline simulation, products included
#      (show_products = TRUE), are excluded, on the grounds that the community already supplies them.
#
# No threshold is placed on the magnitude of the growth gain: every exchange reaction with a non-zero reduced cost
# is retained. The gain is recorded per round rather than acting as an undeclared filter: obj is the objective
# before the relaxation of that round and obj_after the objective once that round's reactions have been relaxed, so
# that obj_after / obj on the first-round rows is the growth gain of the set that the analysis actually uses. The
# downstream analysis keeps the first round only (supplement_round = 1 in the analysis script), because later
# rounds return interchangeable alternatives rather than genuine constraints, and a gain computed across all three
# rounds would overstate the effect of the retained set.
#
# The reactions identified are unchanged from the previous version of this script: the limiting set of each round is
# read from the dual solution before that round's bounds are altered, exactly as before, and the only additions are
# the bookkeeping column and the arena concentration conversion.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript predict_supplements.R <ID>")
}
Ind = args[1]
library(BacArena)
library(stringr)
source("/home/sli/personal/sli/New_BacArena_project/solver_limits.R")

setwd("~/personal/sli/New_BacArena_project/")
source("medium_helpers.R")

scfas = c("EX_ac(e)","EX_ppa(e)","EX_succ(e)","EX_lac_D(e)","EX_lac_L(e)","EX_for(e)","EX_but(e)")

# The unconstrained models are used here: the function applies the medium itself, so a model that has already been
# through GEMs_constraint would be constrained twice and give a different answer
GEMs_data_list = readRDS('all_GEMs_raw.rds')

beneficial_met_pred = function(model, medium_comp, eval_obj,
                               redcost_cutoff = -1e-6, max_rounds = 3) {
  diet_ex = as.character(medium_comp[,1])
  diet_val = as.numeric(medium_comp[,2])
  reactions_v = grep(pattern = "EX_", model@react_id, value = TRUE, fixed = TRUE)
  diet_pos = which(diet_ex %in% reactions_v, arr.ind = TRUE)
  diet_ex = diet_ex[diet_pos]
  diet_val = -1 * diet_val[diet_pos]
  diet_val[abs(diet_val) > 1000] = -1000

  m = changeBounds(model = model, lb = rep(0, length(reactions_v)),
                   ub = rep(1000, length(reactions_v)), react = reactions_v)
  m = changeBounds(model = m, lb = diet_val,
                   ub = rep(1000, length(diet_val)), react = diet_ex)

  found = data.frame(react = character(0), round = integer(0), obj = numeric(0),
                     obj_after = numeric(0), stringsAsFactors = FALSE)
  for (r in seq_len(max_rounds)) {
    o = optimizeProb(m, poCmd = list("getRedCosts"))
    rc = as.numeric(postProc(o)@pa[[1]])
    ex_idx = grep("EX_", m@react_id, fixed = TRUE)
    lim = m@react_id[ex_idx][rc[ex_idx] < redcost_cutoff]
    lim = setdiff(lim, found$react)
    if (length(lim) == 0) break
    # The limiting set of this round is fixed before the bounds are altered, so the reactions recorded are the same
    # as they would be without the obj_after column
    m = changeBounds(m, lb = rep(-1000, length(lim)),
                     ub = rep(1000, length(lim)), react = lim)
    found = rbind(found, data.frame(react = lim, round = r, obj = o@lp_obj,
                                    obj_after = optimizeProb(m)@lp_obj,
                                    stringsAsFactors = FALSE))
  }

  found[!found$react %in% names(getVarSubs(object = eval_obj, show_products = TRUE)), ]
}

run_one = function(diet_type) {
  eval_file = file.path(paste0("Ind_eval_results_no_treat_", tolower(diet_type)),
                        paste0(Ind, "_eval_result_", tolower(diet_type), ".rds"))
  eval_obj = readRDS(eval_file)

  # The uptake bounds of the screen are the arena concentrations, not the pre-absorption medium, so that a
  # metabolite present in the medium but scarce in the arena can be identified as limiting
  medium_comp = read.table(paste0("new_", tolower(diet_type), "_diet.txt"), sep = '\t')
  medium_comp[, 2] = arena_concentration(as.character(medium_comp[, 1]),
                                         as.numeric(medium_comp[, 2]))

  mod_id_to_key = setNames(names(GEMs_data_list),
                           vapply(GEMs_data_list, function(m) m@mod_id, character(1)))
  scfa_flux = plotReaActivity(simlist = eval_obj, reactions = scfas, ret_data = TRUE)
  producer_ids = unique(subset(scfa_flux, mflux > 0)$spec)
  producer_keys = mod_id_to_key[producer_ids]
  producer_keys = producer_keys[!is.na(producer_keys)]

  cat(Ind, " ", diet_type, ": ", length(producer_keys), " SCFA producers\n", sep = '')

  res = lapply(setNames(producer_keys, producer_keys), function(k) {
    out = beneficial_met_pred(model = GEMs_data_list[[k]], medium_comp = medium_comp,
                              eval_obj = eval_obj)
    if (nrow(out) > 0) out$model = k
    out
  })

  res_df = do.call(rbind, res[vapply(res, nrow, integer(1)) > 0])
  if (is.null(res_df)) {
    res_df = data.frame(react = character(0), round = integer(0), obj = numeric(0),
                        obj_after = numeric(0), model = character(0),
                        stringsAsFactors = FALSE)
  }
  rownames(res_df) = NULL

  # The counts and the growth gain are reported for the first round alone, to match the set the analysis retains
  first = res_df[res_df$round == 1, , drop = FALSE]
  cat(Ind, " ", diet_type, ": ", length(unique(first$react)),
      " limiting metabolites across ", length(unique(first$model)), " producers (round 1); ",
      length(unique(res_df$react)), " across all rounds\n", sep = '')
  if (nrow(first) > 0) {
    gain = unique(first[, c("model", "obj", "obj_after")])
    gain_ratio = gain$obj_after / gain$obj
    gain_ratio = gain_ratio[is.finite(gain_ratio) & gain$obj > 0]
    if (length(gain_ratio) > 0) {
      cat(Ind, " ", diet_type, ": round 1 growth gain median ", round(median(gain_ratio), 3),
          ", range ", round(min(gain_ratio), 3), " to ", round(max(gain_ratio), 3), "\n", sep = '')
    }
  }

  out_dir = paste0("supplement_pred_", tolower(diet_type))
  dir.create(out_dir, showWarnings = FALSE)
  saveRDS(res_df, file.path(out_dir, paste0(Ind, "_needed_mets.rds")))
}

run_one('Breast')
run_one('Formula')
cat("Finished ", Ind, "\n", sep = '')
