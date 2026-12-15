# ==================================================================================================================
# By which reactions can each reconstruction release butyrate
#
# Two reconstructions account for the butyrate in a substantial share of the simulated communities while neither
# organism is a characterised butyrate producer. This script asks, for each of them, which reactions the model
# actually needs in order to release butyrate, and compares that with two reconstructions of organisms that are
# characterised butyrate producers.
#
# Butyrate fermentation in the gut Firmicutes proceeds from two acetyl-CoA through acetoacetyl-CoA,
# 3-hydroxybutyryl-CoA and crotonoyl-CoA to butyryl-CoA, and then to butyrate. The reduction of crotonoyl-CoA to
# butyryl-CoA is carried by the butyryl-CoA dehydrogenase and electron transferring flavoprotein complex, BTCOADH
# in these models, and the terminal step by either butyryl-CoA:acetate CoA-transferase, BTCOAACCOAT, or by
# phosphate butyryltransferase with butyrate kinase, PBUTT and BUTKr.
#
# The flux values of a single optimum are not interpretable on their own, because these models contain reversible
# transferase pairs that carry large equal and opposite fluxes in a futile cycle at the bounds. The usable evidence
# is which single reaction, when blocked, removes the ability to release butyrate at all.
#
#   Needs: breast_all_GEMs_needed.rds and formula_all_GEMs_needed.rds, the constrained models used in the
#          simulations, so that the result describes the models as they were simulated rather than as distributed
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")
suppressMessages(library(sybil))
source("solver_limits.R")

# The canonical route, its two terminal branches, and the beta oxidation dehydrogenase that can substitute for the
# reduction step when it is left reversible
reaction_pattern <- paste("ACACT1", "HACD1", "ECOAH1", "BTCOADH", "BTCOAACCOAT",
                          "BUTKr", "PBUTT", "ACOAD1", "BCOAACT", "BUTCTr",
                          "BUTt", "EX_but", sep = "|")

targets <- list(
  Citrobacter = list(pat = "Citrobacter_farmeri", medium = "breast"),
  Clostridioides = list(pat = "Clostridioides_difficile", medium = "breast"),
  Roseburia = list(pat = "Roseburia_hominis", medium = "breast"),
  Finegoldia = list(pat = "Finegoldia_magna", medium = "formula"))

cons <- list(breast = readRDS("breast_all_GEMs_needed.rds"),
             formula = readRDS("formula_all_GEMs_needed.rds"))

report <- NULL
for (nm in names(targets)) {
  pat <- targets[[nm]]$pat
  lib <- cons[[targets[[nm]]$medium]]
  k <- grep(pat, names(lib), value = TRUE)
  if (length(k) != 1) { cat("\n", nm, ": expected one model, found ", length(k), "\n", sep = ""); next }
  m <- lib[[k]]
  
  cat("\n================================================================\n")
  cat(nm, "   model: ", k, "\n", sep = "")
  cat("================================================================\n")
  
  r <- grep(reaction_pattern, m@react_id, value = TRUE)
  cat("butyrate related reactions present:", length(r), "\n")
  for (i in r) {
    j <- which(m@react_id == i)
    cat(sprintf("  %-14s %s\n", i, m@react_name[j]))
  }
  
  canonical <- c("BTCOADH", "BTCOAACCOAT", "BUTKr", "PBUTT")
  cat("\ncanonical reactions:\n")
  for (i in canonical) cat(sprintf("  %-14s %s\n", i, if (i %in% m@react_id) "present" else "ABSENT"))
  
  if (!"EX_but(e)" %in% m@react_id) { cat("\nno butyrate exchange, nothing to maximise\n"); next }
  
  m2 <- changeObjFunc(m, react = "EX_but(e)", obj_coef = 1)
  s <- optimizeProb(m2)
  cat("\nmaximum butyrate export:", signif(s@lp_obj, 6), "   solver status:", s@lp_stat, "\n")
  if (s@lp_obj <= 0) { cat("butyrate cannot be released under the simulated bounds\n"); next }
  
  fd <- getFluxDist(s)
  cat("\nflux at the optimum and the effect of blocking each reaction on its own.\n")
  cat("Flux values are not interpretable where futile cycles sit at the bounds; the blocking column is.\n")
  for (i in r) {
    j <- which(m@react_id == i)
    o <- optimizeProb(changeBounds(m2, lb = 0, ub = 0, react = i))
    essential <- o@lp_obj < 1e-9
    cat(sprintf("  %-14s flux %12.4f   lb %8.1f ub %8.1f   blocked %12.6f   %s\n",
                i, fd[j], m@lowbnd[j], m@uppbnd[j], o@lp_obj,
                if (essential) "ESSENTIAL" else ""))
    report <- rbind(report, data.frame(
      organism = nm, model = k, reaction = i, flux = fd[j],
      lb = m@lowbnd[j], ub = m@uppbnd[j],
      max_blocked = o@lp_obj, essential = essential, stringsAsFactors = FALSE))
  }
}

cat("\n==================== essential reactions by organism ====================\n")
if (!is.null(report)) {
  for (nm in unique(report$organism)) {
    e <- report$reaction[report$organism == nm & report$essential]
    cat(sprintf("  %-16s %s\n", nm, paste(e, collapse = ", ")))
  }
}

write.table(report, file = "butyrate_pathway_check.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten butyrate_pathway_check.txt\n")