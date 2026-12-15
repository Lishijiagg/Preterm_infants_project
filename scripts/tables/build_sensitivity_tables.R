# ==================================================================================================================
# Assemble the sensitivity analysis supplementary tables
#
# Eleven tables, each answering one question. Tables 1 and 2 come from the two files rebuild_envelope_tables.R
# already wrote and are only merged and relabelled here, so that script stays the single place where the envelope
# and the permutation classification are computed. Tables 3 to 7 are built here from the stored results.
#
# No analysis is recomputed. Every number is read from a stored object, relabelled, and written out.
#
#   Needs, in the project directory:
#     Table_flux_envelope_strains.txt, Table_flux_envelope_residents.txt, Table_fba_uniqueness.txt
#     sensitivity/strain_assignment.rds, sensitivity/strain_assignment_pool.txt
#     sensitivity/assignment_alternatives.txt
#     community_size_summary.txt, oxygen_products_summary.txt
#     reseed_noise_amplitude.txt, reseed_noise_bias.txt, reseed_noise_state.txt
#
#   Writes, all prefixed Table_sens_ so they group together in the directory:
#     Table_sens_flux_envelope.txt       capability bounds, candidate strains and residents in one table
#     Table_sens_fba_uniqueness.txt      exchange flux across six permutations of the reaction order
#     Table_sens_assignment_draws.txt    quantities recomputed over 100 redraws of the within-genus assignment
#     Table_sens_assignment_pool.txt     the candidate pool each genus was drawn from
#     Table_sens_assignment_alts.txt     the sequence variants for which a distinct alternative existed
#     Table_sens_community_size.txt      terminal products at 500 against 5,000 individuals
#     Table_sens_oxygen.txt              terminal products across the oxygen gradient
#     Table_sens_reseed.txt              dispersion across five random initializations
#     Table_sens_bifido_repertoire.txt   HMO repertoire of every candidate Bifidobacterium reconstruction
#     Table_sens_effect_stability.txt    stability of the reported contrasts across the five initializations
#     Table_sens_oxygen_composition.txt  community composition across the oxygen gradient
#
# Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

# A field holding a tab or a newline is what broke the earlier supplementary tables, so nothing is written until
# this passes. Column labels are applied here as well, so every table leaves with readable headers.
write_sens <- function(d, file, labels) {
  if (!all(names(d) %in% names(labels))) {
    cat("columns with no label:", paste(setdiff(names(d), names(labels)), collapse = ", "), "\n")
    stop("Add the missing labels before writing")
  }
  names(d) <- unname(labels[names(d)])
  chr <- sapply(d, is.character)
  if (any(sapply(d[, chr, drop = FALSE], function(x) any(grepl("[\t\r\n]", x))))) {
    stop("A field holds a separator; the table would not parse")
  }
  d <- round_numeric(d)
  write.table(d, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  cat(sprintf("written %-38s rows=%-6d columns=%d\n", file, nrow(d), ncol(d)))
}

read_tab <- function(p) read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)

# Fifteen significant digits carry no information in a supplementary table. Columns whose values are all whole
# numbers are left alone so that counts stay counts.
round_numeric <- function(d, digits = 4) {
  for (k in names(d)) {
    x <- d[[k]]
    if (!is.numeric(x)) next
    fin <- x[is.finite(x)]
    if (length(fin) > 0 && all(fin == round(fin))) next
    d[[k]] <- signif(x, digits)
  }
  d
}

# ---- 1. Capability bounds, the two sets in one table -----------------------------------------------------------
# The two files carry identical columns apart from the identifier, so a set column is all the merge needs.
es <- read_tab("Table_flux_envelope_strains.txt")
er <- read_tab("Table_flux_envelope_residents.txt")
names(es)[names(es) == "strain"] <- "model"
es$set <- "Candidate intervention strain"
er$set <- "Resident reconstruction"
common <- c("set", "model", "medium", "compound", "reaction", "in_model", "min_flux", "max_flux")
if (!all(common %in% names(es)) || !all(common %in% names(er))) {
  cat("strains file columns:", paste(names(es), collapse = ", "), "\n")
  cat("residents file columns:", paste(names(er), collapse = ", "), "\n")
  stop("The two envelope files do not share the expected columns")
}
env <- rbind(es[, common], er[, common])
cat("envelope rows, strains:", nrow(es), " residents:", nrow(er), " merged:", nrow(env), "\n")

write_sens(env, "Table_sens_flux_envelope.txt", c(
  set = "Model set",
  model = "Reconstruction",
  medium = "Medium",
  compound = "Compound",
  reaction = "Exchange reaction",
  in_model = "Reaction present in the reconstruction",
  min_flux = "Minimum flux, mmol per gDW per h",
  max_flux = "Maximum flux, mmol per gDW per h"))

# ---- 2. Permutation uniqueness ---------------------------------------------------------------------------------
un <- read_tab("Table_fba_uniqueness.txt")
cat("\nuniqueness columns:", paste(names(un), collapse = " | "), "\n")
write_sens(un, "Table_sens_fba_uniqueness.txt", c(
  set = "Model set",
  model = "Reconstruction",
  strain = "Strain",
  medium = "Medium",
  compound = "Compound",
  reaction = "Exchange reaction",
  permutations_solved = "Permutations solved",
  min_flux = "Minimum flux over the permutations, mmol per gDW per h",
  max_flux = "Maximum flux over the permutations, mmol per gDW per h",
  relative_spread = "Relative spread",
  min_at_trace_bound = "Lower bound at the trace uptake allowance",
  classification = "Classification"))

# ---- 3. Within-genus reassignment, the 100 redraws -------------------------------------------------------------
sa <- readRDS("sensitivity/strain_assignment.rds")
cat("\nscopes:", paste(names(sa$scopes), collapse = ", "), "\n")
cat("but_draws columns:", paste(colnames(sa$scopes[[1]]$but_draws), collapse = " | "), "\n")
cat("quad_draws columns:", paste(colnames(sa$scopes[[1]]$quad_draws), collapse = " | "), "\n")

# The two scopes differ in how far a reconstruction may be moved within its genus. If every stored quantity is
# identical between them, the wider scope was not applied and the table would report one analysis twice.
s1 <- sa$scopes[[1]]
s2 <- sa$scopes[[2]]
same <- identical(s1$hmo_summary, s2$hmo_summary) &&
  identical(s1$gradient_holds, s2$gradient_holds) &&
  identical(s1$but_draws, s2$but_draws) &&
  identical(s1$quad_draws, s2$quad_draws)
cat("the two scopes are identical in every stored quantity:", same, "\n")
if (same) {
  cat("The two scopes return the same numbers throughout. Establish whether the wider scope was applied before\n")
  cat("this table reports it as a second scope.\n")
}

# The observed values of the butyrate quantities are stored outside the scopes, because they do not depend on the
# redraw. They are keyed on the column names of but_draws rather than matched by text, since Term is a substring
# of Preterm and a text match would assign the wrong value.
ob <- sa$observed_but
cat("\nobserved_but:\n")
print(ob)
expect_but <- c("term_capable", "preterm_capable", "p")
if (!identical(colnames(sa$scopes[[1]]$but_draws), expect_but)) {
  cat("but_draws columns:", paste(colnames(sa$scopes[[1]]$but_draws), collapse = ", "), "\n")
  stop("but_draws does not hold the expected three columns; the labels below would be wrong")
}
if (!"capable" %in% rownames(ob) || !all(c("Term", "Preterm") %in% colnames(ob))) {
  stop("observed_but is not the expected capability by group table")
}
but_obs <- c(
  term_capable = as.numeric(ob["capable", "Term"]),
  preterm_capable = as.numeric(ob["capable", "Preterm"]),
  p = as.numeric(sa$observed_but_p)[1])
but_lab <- c(
  term_capable = "Term communities with a butyrate-capable member",
  preterm_capable = "Preterm communities with a butyrate-capable member",
  p = "Fisher exact test of capability against group, p")

scope_label <- c(genus_level = "Genus-level assignments only",
                 all_within = "All assignments within the genus")
rows <- list()
for (nm in names(sa$scopes)) {
  s <- sa$scopes[[nm]]
  h <- as.data.frame(s$hmo_summary, stringsAsFactors = FALSE)
  rows[[length(rows) + 1]] <- data.frame(
    scope = unname(scope_label[nm]),
    quantity = paste("Median HMO exchange reactions carried,", h$quadrant),
    observed = h$observed,
    draw_median = h$draw_med,
    draw_lo = h$draw_lo,
    draw_hi = h$draw_hi,
    n_draws = nrow(s$quad_draws),
    stringsAsFactors = FALSE)
  rows[[length(rows) + 1]] <- data.frame(
    scope = unname(scope_label[nm]),
    quantity = "Draws in which the gradient across the four categories holds, proportion",
    observed = NA_real_,
    draw_median = as.numeric(s$gradient_holds),
    draw_lo = NA_real_,
    draw_hi = NA_real_,
    n_draws = nrow(s$quad_draws),
    stringsAsFactors = FALSE)
  bd <- s$but_draws
  for (k in expect_but) {
    rows[[length(rows) + 1]] <- data.frame(
      scope = unname(scope_label[nm]),
      quantity = unname(but_lab[k]),
      observed = unname(but_obs[k]),
      draw_median = median(bd[, k], na.rm = TRUE),
      draw_lo = unname(quantile(bd[, k], 0.025, na.rm = TRUE)),
      draw_hi = unname(quantile(bd[, k], 0.975, na.rm = TRUE)),
      n_draws = nrow(bd),
      stringsAsFactors = FALSE)
  }
}
dr <- do.call(rbind, rows)
if (any(is.na(dr$observed[grepl("communities with a butyrate", dr$quantity, ignore.case = TRUE)]))) {
  stop("An observed butyrate count is missing; check observed_but")
}

write_sens(dr, "Table_sens_assignment_draws.txt", c(
  scope = "Redraw scope",
  quantity = "Quantity",
  observed = "Value under the assignment used",
  draw_median = "Median over the redraws",
  draw_lo = "2.5th percentile over the redraws",
  draw_hi = "97.5th percentile over the redraws",
  n_draws = "Redraws"))

# ---- 4. The candidate pool each genus was drawn from -----------------------------------------------------------
pool <- read_tab("sensitivity/strain_assignment_pool.txt")
cat("\npool columns:", paste(names(pool), collapse = " | "), "\n")
write_sens(pool, "Table_sens_assignment_pool.txt", c(
  genus = "Genus",
  n_asv = "Sequence variants assigned to the genus",
  n_genus_level = "Sequence variants annotated only to genus",
  n_candidates = "Reconstructions available for the genus",
  n_free_candidates = "Reconstructions not already assigned",
  n_distinct_trait_sets = "Distinct trait sets among the candidates",
  carries_but = "Candidates carrying the butyrate exchange reaction",
  carries_any_hmo = "Candidates carrying any HMO exchange reaction"))

# ---- 5. The sequence variants with a distinct alternative ------------------------------------------------------
alt <- read_tab("sensitivity/assignment_alternatives.txt")
cat("\nalternatives columns:", paste(names(alt), collapse = " | "), "\n")
alt_lab <- c(
  ASV_ID = "Sequence variant",
  Genus = "Genus",
  strain = "Alternative reconstruction",
  renamed_gem = "Reconstruction used",
  library = "Library of the alternative",
  n_hmo = "HMO exchange reactions carried by the alternative, of the eight quantified")
# The HMO abbreviations are passed through as the stored files write them, which is the form used throughout the
# manuscript.
hmo_cols <- setdiff(names(alt), names(alt_lab))
for (k in hmo_cols) alt_lab[k] <- paste(k, "exchange reaction present")
write_sens(alt, "Table_sens_assignment_alts.txt", alt_lab)

# ---- 6. Community size ----------------------------------------------------------------------------------------
cs <- read_tab("community_size_summary.txt")
write_sens(cs, "Table_sens_community_size.txt", c(
  diet = "Medium",
  product = "Fermentation product",
  n = "Infants",
  median_500 = "Median terminal concentration at 500 individuals, mmol per L",
  median_5000 = "Median terminal concentration at 5,000 individuals, mmol per L",
  median_fold = "Median fold change",
  n_detect_500 = "Infants with the product detected at 500 individuals",
  n_detect_5000 = "Infants with the product detected at 5,000 individuals",
  n_gained = "Infants in which the product appeared only at 5,000 individuals",
  n_lost = "Infants in which the product appeared only at 500 individuals",
  p_raw = "Paired test, p",
  p_adj = "Paired test, adjusted p"))

# ---- 7. Oxygen gradient ---------------------------------------------------------------------------------------
# The stored tables label the three levels rather than naming their concentrations, so the labels are mapped here
# and the column can carry its unit. Anoxic is the level the absorption rule produces from the 0.01 mmol/L present
# in both media; the other two are exempt from that rule.
level_conc <- c(anoxic = "0.0005", mid = "0.01", high = "0.1")
map_level <- function(x) {
  v <- unname(level_conc[as.character(x)])
  if (any(is.na(v))) {
    cat("level values with no concentration:",
        paste(sort(unique(as.character(x)[is.na(v)])), collapse = ", "), "\n")
    stop("Add the missing levels to level_conc")
  }
  v
}

ox <- read_tab("oxygen_products_summary.txt")
cat("\nproduct summary level values:", paste(sort(unique(as.character(ox$level))), collapse = " | "), "\n")
ox$level <- map_level(ox$level)
write_sens(ox, "Table_sens_oxygen.txt", c(
  diet = "Medium",
  product = "Fermentation product",
  level = "Oxygen level, mmol per L",
  n = "Infants",
  med_anoxic = "Median terminal concentration under the anoxic condition, mmol per L",
  med_level = "Median terminal concentration at this oxygen level, mmol per L",
  n_up = "Infants in which the concentration rose",
  n_down = "Infants in which the concentration fell",
  p_raw = "Paired test, p",
  p_adj = "Paired test, adjusted p"))

# ---- 8. Dispersion across five random initializations ---------------------------------------------------------
# The three files share the medium and sub keys and hold 14 rows each, so they form one table.
amp <- read_tab("reseed_noise_amplitude.txt")
bia <- read_tab("reseed_noise_bias.txt")
sta <- read_tab("reseed_noise_state.txt")
cat("\nreseed rows, amplitude:", nrow(amp), " bias:", nrow(bia), " state:", nrow(sta), "\n")
rs <- merge(amp, bia, by = c("medium", "sub"), all = TRUE, suffixes = c("", "_bias"))
rs <- merge(rs, sta, by = c("medium", "sub"), all = TRUE)
if (nrow(rs) != nrow(amp)) {
  cat("merged rows:", nrow(rs), " expected:", nrow(amp), "\n")
  stop("The three reseed files did not merge one to one; check the keys")
}
cat("reseed merged columns:", paste(names(rs), collapse = " | "), "\n")
write_sens(rs, "Table_sens_reseed.txt", c(
  medium = "Medium",
  sub = "Fermentation product",
  n_usable = "Infants with a usable pair",
  median_abs_diff = "Median absolute difference between initializations, mmol per L",
  max_abs_diff = "Largest absolute difference between initializations, mmol per L",
  median_level = "Median concentration, mmol per L",
  median_fold = "Median fold difference between initializations",
  median_abs_l2fc = "Median absolute log2 fold difference",
  p90_abs_l2fc = "90th percentile of the absolute log2 fold difference",
  max_abs_l2fc = "Largest absolute log2 fold difference",
  n_complete = "Infants with all five initializations",
  statistic = "Friedman statistic",
  p = "Friedman test, p",
  p.adj = "Friedman test, adjusted p",
  always_absent = "Infants in which the product was absent under every initialization",
  present_1 = "Infants in which the product was present under one initialization",
  present_2 = "Infants in which the product was present under two initializations",
  present_3 = "Infants in which the product was present under three initializations",
  present_4 = "Infants in which the product was present under four initializations",
  always_present = "Infants in which the product was present under every initialization",
  n_switching = "Infants in which presence changed between initializations"))

# ---- 9. HMO repertoire of the candidate Bifidobacterium reconstructions ----------------------------------------
# The first of the two ways in which the within-genus assignment was assessed: the repertoire of every candidate
# reconstruction of the genus against the one the abundance-ordered rule selected.
bf <- read_tab("sensitivity/bifido_repertoire.txt")
cat("\nbifido repertoire columns:", paste(names(bf), collapse = " | "), "\n")
bf_lab <- c(
  library = "Model library",
  strain = "Reconstruction",
  n_hmo = "HMO exchange reactions carried, of the eight quantified")
for (k in setdiff(names(bf), names(bf_lab))) bf_lab[k] <- paste(k, "exchange reaction present")
write_sens(bf, "Table_sens_bifido_repertoire.txt", bf_lab)

# ---- 10. Stability of the reported effects across the five initializations --------------------------------------
# The single arm contrasts and the synergy contrasts carry identical columns and the contrast column already tells
# them apart, so they form one table.
e1 <- read_tab("errbar_single_arm.txt")
e2 <- read_tab("errbar_synergy.txt")
if (!identical(names(e1), names(e2))) {
  cat("single arm columns:", paste(names(e1), collapse = ", "), "\n")
  cat("synergy columns:", paste(names(e2), collapse = ", "), "\n")
  stop("The two contrast files do not share their columns; they cannot be stacked")
}
ef <- rbind(e1, e2)
cat("\ncontrast rows, single arm:", nrow(e1), " synergy:", nrow(e2), " stacked:", nrow(ef), "\n")
cat("contrasts present:", paste(sort(unique(ef$contrast)), collapse = " | "), "\n")
write_sens(ef, "Table_sens_effect_stability.txt", c(
  contrast = "Contrast",
  medium = "Medium",
  sub = "Fermentation product",
  effect_rep0 = "Cohort median effect under the initialization used throughout, mmol per L",
  effect_min_over_reps = "Smallest cohort median effect over the five initializations, mmol per L",
  effect_max_over_reps = "Largest cohort median effect over the five initializations, mmol per L",
  interval_excludes_zero = "Interval over the initializations excludes zero",
  effect_zero_throughout = "Effect zero under every initialization",
  n_reps_same_sign = "Initializations in which the cohort median keeps its sign",
  n_reps_tested = "Initializations tested",
  cancellation = "Within-infant range of the paired effect over the within-infant range of the arm levels",
  effect_range_median = "Median within-infant range of the paired effect, mmol per L",
  level_range_median = "Median within-infant range of the arm levels, mmol per L",
  min_p = "Smallest p over the initializations",
  max_p = "Largest p over the initializations",
  verdict = "Verdict"))

# ---- 11. Community composition across the oxygen gradient ------------------------------------------------------
# The products of the oxygen gradient already have a summary table. The composition does not, only the per-subject
# values, so the same summary is formed here: each added oxygen level against the anoxic end, paired within infant.
oc <- read_tab("oxygen_composition.txt")
cat("\ncomposition columns:", paste(names(oc), collapse = " | "), "\n")
cat("rows:", nrow(oc), "  expected 51 infants x 2 media x 3 levels:", 51 * 2 * 3, "\n")
cat("levels present:", paste(sort(unique(as.character(oc$level))), collapse = " | "), "\n")

lv <- unique(as.character(oc$level))
ref <- lv[grepl("anox", lv, ignore.case = TRUE)]
if (length(ref) != 1) {
  num <- suppressWarnings(as.numeric(lv))
  if (any(is.na(num))) {
    cat("levels:", paste(lv, collapse = ", "), "\n")
    stop("Cannot tell which level is the anoxic reference; set ref by hand")
  }
  ref <- lv[which.min(num)]
}
cat("anoxic reference level:", ref, "\n")
alt_lv <- setdiff(lv, ref)

# The three taxon columns are counts of individuals, so the fraction of the community is formed against total. A
# value above total would mean they are not counts and the fractions below would be wrong.
for (k in c("entero", "bifido", "clostr")) {
  if (any(oc[[k]] > oc$total + 1e-9, na.rm = TRUE)) {
    cat("column exceeding total:", k, "\n")
    stop("The taxon columns are not counts out of total; check how the fractions should be formed")
  }
}
oc$frac_entero <- oc$entero / oc$total
oc$frac_bifido <- oc$bifido / oc$total
oc$frac_clostr <- oc$clostr / oc$total

measures <- c(total = "Terminal community size, individuals",
              frac_entero = "Fraction of the community held by Enterobacteriaceae",
              frac_bifido = "Fraction of the community held by Bifidobacterium",
              frac_clostr = "Fraction of the community held by Clostridium",
              n_species = "Reconstructions present at the end of the simulation")

tol <- 1e-9
out <- list()
for (dt in sort(unique(as.character(oc$diet)))) {
  for (mk in names(measures)) {
    for (al in alt_lv) {
      a <- oc[as.character(oc$diet) == dt & as.character(oc$level) == ref, c("ID", mk)]
      b <- oc[as.character(oc$diet) == dt & as.character(oc$level) == al, c("ID", mk)]
      m <- merge(a, b, by = "ID", suffixes = c("_ref", "_alt"))
      x <- m[[paste0(mk, "_ref")]]
      y <- m[[paste0(mk, "_alt")]]
      keep <- is.finite(x) & is.finite(y)
      x <- x[keep]
      y <- y[keep]
      p <- tryCatch(suppressWarnings(wilcox.test(x, y, paired = TRUE)$p.value),
                    error = function(e) NA_real_)
      out[[length(out) + 1]] <- data.frame(
        diet = dt,
        measure = unname(measures[mk]),
        level = map_level(al),
        n = length(x),
        med_anoxic = if (length(x) > 0) median(x) else NA_real_,
        med_level = if (length(y) > 0) median(y) else NA_real_,
        n_up = sum(y > x + tol),
        n_down = sum(y < x - tol),
        p_raw = p,
        stringsAsFactors = FALSE)
    }
  }
}
ocs <- do.call(rbind, out)

# The products of the same gradient are corrected over both media together, which is established from their own
# table: the largest p under formula is unchanged by correction while the largest under breast milk is raised, so
# the two media sit in one correction set of 28 tests. The same scope is used here, giving one set of 20.
ocs$p_adj <- p.adjust(ocs$p_raw, method = "BH")
cat("composition summary rows:", nrow(ocs), "  expected", length(unique(ocs$diet)) *
      length(measures) * length(alt_lv), "\n")
if (nrow(ocs) != length(unique(ocs$diet)) * length(measures) * length(alt_lv)) {
  stop("The composition summary does not hold one row per medium, measure and level")
}
# Rows whose differences are all zero yield no test. p.adjust leaves them out of n, so the correction set is the
# number of rows that carry a p value, which is what the Supplementary Methods reports.
cat("comparisons carrying a p value, the correction set:", sum(is.finite(ocs$p_raw)),
    " of", nrow(ocs), "rows\n")

write_sens(ocs, "Table_sens_oxygen_composition.txt", c(
  diet = "Medium",
  measure = "Measure",
  level = "Oxygen level, mmol per L",
  n = "Infants",
  med_anoxic = "Median under the anoxic condition",
  med_level = "Median at this oxygen level",
  n_up = "Infants in which the measure rose",
  n_down = "Infants in which the measure fell",
  p_raw = "Paired test, p",
  p_adj = "Paired test, adjusted p"))

cat("\nEleven tables written. The per-subject tables behind them stay in the repository and are not reproduced\n")
cat("here: community_size_by_product, community_size_carbon, community_size_species, oxygen_products,\n")
cat("oxygen_composition, oxygen_carbon, reseed_noise_per_subject.\n")