# ==================================================================================================================
# Which organism carries the butyrate in each simulated community
#
# A reviewer observed that the butyrate reported in the published simulations is attributed to Citrobacter farmeri
# and Clostridioides difficile, which is not a meaningful butyrate producing network. This script quantifies that
# attribution, and it does so per subject rather than by summing flux across the cohort, because a cohort sum is
# dominated by the few subjects with the largest absolute fluxes and overstates how general their contribution is.
#
# The contribution of a species is its exchange flux weighted by the number of individuals of that species at that
# time step, summed over time. The flux table alone is not a contribution: a species present at a few individuals
# can carry a large flux per individual and still account for almost none of the product.
#
# Three quantities are reported.
#
#   1. For each community, which species accounts for the largest share of the butyrate secreted, the size of that
#      share, and how many species secrete at all. This is the statistic the attribution claim should rest on.
#   2. The cohort sum by species, reported alongside the number of subjects each species appears in, so that a
#      large share carried by two subjects cannot be read as a general result.
#   3. The balance between secretion and uptake, since some reconstructions take butyrate up rather than release it.
#
#   Needs: extracted_<condition>/ directories holding the per-subject tables written by extract_eval.R
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

conditions_51 <- c("no_treat_breast", "no_treat_formula")
conditions_40 <- c("pro_breast", "pro_formula", "syn_breast_d10", "syn_formula_d10")

ids_51 <- readLines("id_list.txt")
ids_51 <- ids_51[nzchar(ids_51)]
ids_40 <- readLines("id_list_preterm.txt")
ids_40 <- ids_40[nzchar(ids_40)]

meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")
grp <- setNames(as.character(meta$group), as.character(meta$ID))

# Organisms with a characterised butyrate producing pathway, used only to classify the output and not in any
# calculation. Finegoldia magna and Anaerococcus are deliberately absent: the predominant fermentation product of
# F. magna is acetate rather than butyrate, and Anaerococcus was not verified.
canonical_pat <- paste("Faecalibacterium", "Roseburia", "Eubacterium", "Anaerostipes",
                       "Clostridium_innocuum", "Clostridioides_difficile", "Subdoligranulum",
                       "PRO_CBU", sep = "|")

# ---- Per subject contribution of each species -------------------------------------------------------------------
contributions <- function(cond, id) {
  f <- file.path(paste0("extracted_", cond), paste0(id, ".rds"))
  if (!file.exists(f)) return(NULL)
  o <- readRDS(f)
  fl <- o$flux[o$flux$rea == "EX_but(e)", c("spec", "time", "mflux")]
  if (nrow(fl) == 0) return(NULL)
  g <- o$growth[, c("species", "time", "value")]
  names(g) <- c("spec", "time", "n")
  m <- merge(fl, g, by = c("spec", "time"))
  if (nrow(m) == 0) return(NULL)
  m$contrib <- m$mflux * m$n
  s <- aggregate(contrib ~ spec, data = m, FUN = sum)
  s$spec <- as.character(s$spec)
  s$ID <- id
  s$cond <- cond
  s
}

all_contrib <- NULL
no_flux <- NULL
for (cond in c(conditions_51, conditions_40)) {
  ids <- if (cond %in% conditions_51) ids_51 else ids_40
  for (id in ids) {
    s <- contributions(cond, id)
    if (is.null(s)) {
      no_flux <- rbind(no_flux, data.frame(cond = cond, ID = id, stringsAsFactors = FALSE))
    } else {
      all_contrib <- rbind(all_contrib, s)
    }
  }
}

cat("==================== communities without any butyrate flux ====================\n")
cat("No EX_but(e) row of either sign appears in the flux table for these, so no organism carried flux\n")
print(table(no_flux$cond))

# ==================================================================================================================
# 1. The dominant secretor in each community
# ==================================================================================================================
cat("\n==================== dominant secretor per community ====================\n")
dominant <- NULL
for (cond in unique(all_contrib$cond)) {
  d <- all_contrib[all_contrib$cond == cond & all_contrib$contrib > 0, ]
  for (id in unique(d$ID)) {
    s <- d[d$ID == id, ]
    s <- s[order(-s$contrib), ]
    dominant <- rbind(dominant, data.frame(
      cond = cond, ID = id, group = grp[[id]],
      top = s$spec[1], top_share = s$contrib[1] / sum(s$contrib),
      n_secretors = nrow(s),
      top_canonical = grepl(canonical_pat, s$spec[1]),
      stringsAsFactors = FALSE))
  }
}

for (cond in unique(dominant$cond)) {
  d <- dominant[dominant$cond == cond, ]
  cat("\n---- ", cond, "   communities with secretion: ", nrow(d), " ----\n", sep = "")
  print(sort(table(d$top), decreasing = TRUE))
  cat("median share held by the dominant secretor:", round(median(d$top_share), 3),
      "   median number of secreting species:", median(d$n_secretors), "\n")
  cat("dominant secretor has a characterised butyrate pathway in",
      sum(d$top_canonical), "of", nrow(d), "communities\n")
}

# ==================================================================================================================
# 2. The cohort sum, reported with the number of subjects
# ==================================================================================================================
cat("\n==================== cohort sum by species, with subject counts ====================\n")
cat("A large share held by few subjects is not a general result, so the two columns are read together\n")
for (cond in unique(all_contrib$cond)) {
  d <- all_contrib[all_contrib$cond == cond & all_contrib$contrib > 0, ]
  t <- aggregate(contrib ~ spec, data = d, FUN = sum)
  t$n_subj <- sapply(t$spec, function(s) length(unique(d$ID[d$spec == s])))
  t$share_pct <- round(t$contrib / sum(t$contrib) * 100, 2)
  t <- t[order(-t$contrib), ]
  cat("\n---- ", cond, " ----\n", sep = "")
  print(head(data.frame(spec = t$spec, share_pct = t$share_pct, n_subj = t$n_subj), 10), row.names = FALSE)
}

# ==================================================================================================================
# 3. Secretion against uptake
# ==================================================================================================================
cat("\n==================== secretion against uptake ====================\n")
balance <- NULL
for (cond in unique(all_contrib$cond)) {
  d <- all_contrib[all_contrib$cond == cond, ]
  for (id in unique(d$ID)) {
    s <- d[d$ID == id, ]
    balance <- rbind(balance, data.frame(
      cond = cond, ID = id, group = grp[[id]],
      secretion = sum(s$contrib[s$contrib > 0]),
      uptake = sum(s$contrib[s$contrib < 0]),
      entero = sum(s$contrib[grepl("Escherichia|Enterobacter|Klebsiella|Citrobacter", s$spec)]),
      stringsAsFactors = FALSE))
  }
}
balance$uptake_ratio <- -balance$uptake / pmax(balance$secretion, 1e-9)
for (cond in unique(balance$cond)) {
  b <- balance[balance$cond == cond, ]
  cat("\n---- ", cond, "   n = ", nrow(b), " ----\n", sep = "")
  cat("median uptake as a fraction of secretion:", round(median(b$uptake_ratio), 3), "\n")
  cat("communities where Enterobacteriaceae are net consumers:",
      sum(b$entero < 0), "of", nrow(b), "\n")
}

write.table(all_contrib, file = "butyrate_contributions.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(dominant, file = "butyrate_dominant_secretor.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(balance, file = "butyrate_flux_balance.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten butyrate_contributions.txt, butyrate_dominant_secretor.txt and butyrate_flux_balance.txt\n")