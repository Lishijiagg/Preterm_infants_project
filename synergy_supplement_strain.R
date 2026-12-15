# ==================================================================================================================
# Within-individual factorial separation of substrate from strain limitation
#
# Each preterm community was simulated under four conditions of a two by two design: untreated, with the nutrient
# substrates predicted to be growth limiting for that infant brought to ten millimolar, with the seven candidate
# intervention strains introduced, and with both. The synergy term for a product is
#
#   synergy = (both - untreated) - [(substrate - untreated) + (strain - untreated)]
#           = both + untreated - substrate - strain
#
# A positive term means the two interventions together yield more of the product than the sum of their separate
# effects, which is what a substrate and an organism able to use it are expected to do when both are limiting. A
# term at zero means the two act independently, and a negative term means they interfere.
#
# The quantity is computed per infant rather than on group medians, because the medians of the four conditions do
# not stand in the arithmetic relation that the synergy term expresses.
#
# This is the second factorial of the study. The published one crosses the intervention strains with the human milk
# oligosaccharides, so its substrate factor is one particular class of substrate. Here the substrate factor is the
# set of metabolites identified as limiting for the individual community, which is the general form of the question.
#
#   Needs: extracted_no_treat_{diet}, extracted_supp_{diet}_d10, extracted_pro_{diet}, extracted_syn_{diet}_d10
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

detect_floor <- 1e-6

name_map <- c("acetate" = "Acetate", "Acetate" = "Acetate",
              "but" = "Butyrate", "butyrate" = "Butyrate", "Butyrate" = "Butyrate",
              "propionate" = "Propionate", "Propionate" = "Propionate",
              "formate" = "Formate", "Formate" = "Formate",
              "succinate" = "Succinate", "Succinate" = "Succinate",
              "(R)-lactate" = "D-lactate", "D-lactate" = "D-lactate",
              "(S)-lactate" = "L-lactate", "L-lactate" = "L-lactate")

carbon_n <- c(Acetate = 2, Propionate = 3, Butyrate = 4, Formate = 1,
              Succinate = 4, "D-lactate" = 3, "L-lactate" = 3)
products <- names(carbon_n)

# The intervention arms cover the forty preterm infants only
ids <- readLines("id_list_preterm.txt")
ids <- ids[nzchar(ids)]
cat("preterm subjects:", length(ids), "\n")

meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")
grp <- setNames(as.character(meta$group), as.character(meta$ID))

# ---- Loader ------------------------------------------------------------------------------------------------------
cell_of <- function(diet, cell) {
  switch(cell,
         untreated = paste0("extracted_no_treat_", diet),
         substrate = paste0("extracted_supp_", diet, "_d10"),
         strain    = paste0("extracted_pro_", diet),
         both      = paste0("extracted_syn_", diet, "_d10"))
}

scfa_vec <- function(dir, id) {
  f <- file.path(dir, paste0(id, ".rds"))
  if (!file.exists(f)) return(NULL)
  s <- readRDS(f)$scfa_end
  nm <- name_map[as.character(s$sub)]
  if (any(is.na(nm))) stop("Unmapped substance name in ", f, ": ",
                           paste(unique(s$sub[is.na(nm)]), collapse = ", "))
  v <- tapply(s$value, nm, sum)
  out <- setNames(rep(0, length(products)), products)
  out[names(v)] <- v
  out
}

# ---- Assemble the four cells -------------------------------------------------------------------------------------
cells <- c("untreated", "substrate", "strain", "both")
rows <- NULL
missing <- NULL
for (diet in c("breast", "formula")) {
  for (id in ids) {
    v <- list()
    ok <- TRUE
    for (cl in cells) {
      x <- scfa_vec(cell_of(diet, cl), id)
      if (is.null(x)) { ok <- FALSE; missing <- rbind(missing, data.frame(diet = diet, ID = id, cell = cl)) }
      v[[cl]] <- x
    }
    if (!ok) next
    for (p in products) {
      u <- v$untreated[[p]]; s <- v$substrate[[p]]; t <- v$strain[[p]]; b <- v$both[[p]]
      rows <- rbind(rows, data.frame(
        ID = id, diet = diet, group = grp[[id]], product = p,
        untreated = u, substrate = s, strain = t, both = b,
        eff_substrate = s - u, eff_strain = t - u, eff_both = b - u,
        synergy = b + u - s - t, stringsAsFactors = FALSE))
    }
  }
}

if (!is.null(missing)) {
  cat("\nincomplete factorials, excluded:\n")
  print(unique(missing), row.names = FALSE)
}
cat("\ncomplete factorials:", length(unique(paste(rows$ID, rows$diet))), "of", 2 * length(ids), "\n")

# ==================================================================================================================
# 1. The synergy term per product
# ==================================================================================================================
res <- NULL
for (diet in c("breast", "formula")) {
  for (p in products) {
    d <- rows[rows$diet == diet & rows$product == p, ]
    if (nrow(d) < 6) next
    w <- suppressWarnings(wilcox.test(d$synergy))
    res <- rbind(res, data.frame(
      diet = diet, product = p, n = nrow(d),
      med_untreated = median(d$untreated),
      med_eff_substrate = median(d$eff_substrate),
      med_eff_strain = median(d$eff_strain),
      med_eff_both = median(d$eff_both),
      med_synergy = median(d$synergy),
      n_positive = sum(d$synergy > 0),
      p_raw = w$p.value, stringsAsFactors = FALSE))
  }
}
res$p_adj <- p.adjust(res$p_raw, method = "BH")

cat("\n==================== synergy of substrate and strain ====================\n")
for (diet in c("breast", "formula")) {
  r <- res[res$diet == diet, ]
  r <- r[order(r$p_adj), ]
  cat("\n---- ", diet, " ----\n", sep = "")
  print(data.frame(product = r$product,
                   eff_sub = signif(r$med_eff_substrate, 3),
                   eff_str = signif(r$med_eff_strain, 3),
                   eff_both = signif(r$med_eff_both, 3),
                   synergy = signif(r$med_synergy, 3),
                   pos = paste0(r$n_positive, "/", r$n),
                   p_adj = signif(r$p_adj, 3)),
        row.names = FALSE)
}

# ==================================================================================================================
# 2. Which factor dominates, per product
# ==================================================================================================================
cat("\n==================== which factor carries the effect ====================\n")
cat("For each product the two single effects are compared directly, which is the separation the design is for.\n")
for (diet in c("breast", "formula")) {
  cat("\n---- ", diet, " ----\n", sep = "")
  for (p in products) {
    d <- rows[rows$diet == diet & rows$product == p, ]
    if (nrow(d) < 6) next
    w <- suppressWarnings(wilcox.test(d$eff_substrate, d$eff_strain, paired = TRUE))
    lab <- if (median(d$eff_substrate) > median(d$eff_strain)) "substrate" else "strain"
    cat(sprintf("  %-11s substrate %10.4f   strain %10.4f   larger: %-9s paired p = %.4g\n",
                p, median(d$eff_substrate), median(d$eff_strain), lab, w$p.value))
  }
}

# ==================================================================================================================
# 3. Carbon weighted synergy
# ==================================================================================================================
cat("\n==================== carbon weighted synergy ====================\n")
carb <- NULL
for (diet in c("breast", "formula")) {
  for (id in unique(rows$ID[rows$diet == diet])) {
    d <- rows[rows$diet == diet & rows$ID == id, ]
    carb <- rbind(carb, data.frame(
      ID = id, diet = diet, group = d$group[1],
      c_untreated = sum(d$untreated * carbon_n[d$product]),
      c_substrate = sum(d$eff_substrate * carbon_n[d$product]),
      c_strain = sum(d$eff_strain * carbon_n[d$product]),
      c_both = sum(d$eff_both * carbon_n[d$product]),
      c_synergy = sum(d$synergy * carbon_n[d$product]), stringsAsFactors = FALSE))
  }
}
for (diet in c("breast", "formula")) {
  d <- carb[carb$diet == diet, ]
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("  median carbon effect, substrate alone", signif(median(d$c_substrate), 4),
      "   strain alone", signif(median(d$c_strain), 4),
      "   both", signif(median(d$c_both), 4), "\n")
  cat("  median carbon synergy", signif(median(d$c_synergy), 4),
      "   positive in", sum(d$c_synergy > 0), "of", nrow(d), "\n")
  print(suppressWarnings(wilcox.test(d$c_synergy)))
  cat("  by group, median carbon synergy:\n")
  print(signif(tapply(d$c_synergy, d$group, median), 4))
  g <- unique(d$group)
  if (length(g) == 2) print(suppressWarnings(wilcox.test(c_synergy ~ group, data = d)))
}

# ==================================================================================================================
# Output
# ==================================================================================================================
write.table(rows, file = "synergy_substrate_strain_by_product.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(res, file = "synergy_substrate_strain_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(carb, file = "synergy_substrate_strain_carbon.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten synergy_substrate_strain_by_product.txt, synergy_substrate_strain_summary.txt",
    "and synergy_substrate_strain_carbon.txt\n")