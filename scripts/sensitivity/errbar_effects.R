# ==================================================================================================================
# Dispersion of the paired intervention effects across initialisations
#
# The intervention effects reported in the manuscript are paired differences taken within a subject under common
# random numbers, so the initialisation is held fixed between the two arms and its variance is expected to cancel.
# That expectation rests on the order in which the scripts consume random numbers and had never been measured. This
# script measures it: every intervention arm was rerun under the four additional seeds the baseline already
# carried, so the paired difference can be formed once per seed and its spread read off directly.
#
# Replicate 0 is the run used everywhere else in the manuscript. Replicates 1 to 4 differ from it only in SEED_REP.
# All five replicates exist for every arm, so each paired difference is formed within a replicate, never across.
#
# Everything here is a difference in mM and never a ratio of concentrations. A ratio between two small
# concentrations is uninterpretable while a difference stays interpretable at any level, and the quantity to
# compare against an intervention effect has to be in the same units as that effect.
#
# Three quantities are reported per contrast and product, and the first two are the ones to quote:
#
#   interval      the cohort median effect in each of the five initialisations, reported as its smallest and
#                 largest value. This is the statistic the manuscript reports, computed five times. An interval
#                 that excludes zero in all five is a result that does not depend on the initialisation.
#   sign          in how many of the five the cohort median keeps the sign it holds at replicate 0.
#   cancellation  the within subject range of the paired effect over the five initialisations, divided by the
#                 within subject range of the arm levels that enter the contrast, over the same five. Both are
#                 ranges over the same five numbers for the same subject, so the two are on one footing. Near zero
#                 means the pairing removed the initialisation from the effect. Near 1.4 means the two arms behave
#                 as if independent, since the variance of a difference of two independent quantities is their sum.
#                 Above that means the arms move against each other and the pairing makes the effect noisier than
#                 the levels it is built from.
#
# An earlier version of this script divided the range of the effect by the median pairwise absolute difference of
# the baseline level taken from reseed_noise.R. That comparison is not valid and its output should be discarded:
# a range over five values runs about 2.5 times a median pairwise difference, the difference of two arms carries
# the variance of both even when the pairing works perfectly, and the supplementation arms sit at concentrations
# several times the baseline, so the denominator was the wrong size for three separate reasons at once.
#
# Two synergy terms are formed, each the interaction contrast of its own two by two design within a replicate. The
# nutrient by strain term is syn - supp - pro + base and exists under both media. The HMO by strain term is
# hmo_pro - hmo - pro + base and exists under the formula condition only, since the two HMO arms were run there.
# Nothing in summarise_contrast needs to know which is which: a contrast whose columns are absent under a medium
# yields no finite values for that medium and is skipped.
#
# One limit applies to every p value below. These ten infants are the subset chosen for the initialisation
# analysis, while the factorial in the manuscript rests on all forty preterm infants, so a p value here carries the
# power of ten paired observations and cannot be compared against the published one. Significance is not the
# criterion in this script. The interval and the sign are.
#
#   Needs: extracted_{no_treat,pro}_{breast,formula}{,_s1..s4}/<ID>.rds
#          extracted_{supp,syn}_{breast,formula}_d10{,_s1..s4}/<ID>.rds
#          extracted_{hmo,hmo_pro}_formula{,_s1..s4}/<ID>.rds
#          id_list_reseed.txt
#   Writes: errbar_per_subject.txt, errbar_single_arm.txt, errbar_synergy.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

reps <- c("", "_s1", "_s2", "_s3", "_s4")
rep_lab <- paste0("rep", seq_along(reps) - 1)
ids <- trimws(readLines("id_list_reseed.txt"))
ids <- ids[nzchar(ids)]

name_map <- c(
  "acetate" = "Acetate", "Acetate" = "Acetate",
  "butyrate" = "Butyrate", "Butyrate" = "Butyrate", "but" = "Butyrate",
  "propionate" = "Propionate", "Propionate" = "Propionate",
  "succinate" = "Succinate", "Succinate" = "Succinate",
  "formate" = "Formate", "Formate" = "Formate",
  "(S)-lactate" = "(S)-Lactate", "L-lactate" = "(S)-Lactate",
  "(R)-lactate" = "(R)-Lactate", "D-lactate" = "(R)-Lactate"
)
products <- c("Acetate", "Formate", "Propionate", "Butyrate", "Succinate", "(S)-Lactate", "(R)-Lactate")
media <- c("breast", "formula")
all_arms <- c("base", "pro", "supp", "syn", "hmo", "hmo_pro")

# The supplementation and combined arms exist only at a target of 10 mM, the dose the factorial was run at.
arm_dir <- function(arm, medium, rep) {
  if (arm == "base") return(paste0("extracted_no_treat_", medium, rep))
  if (arm == "pro") return(paste0("extracted_pro_", medium, rep))
  if (arm == "supp") return(paste0("extracted_supp_", medium, "_d10", rep))
  if (arm == "syn") return(paste0("extracted_syn_", medium, "_d10", rep))
  if (arm == "hmo") return(paste0("extracted_hmo_formula", rep))
  if (arm == "hmo_pro") return(paste0("extracted_hmo_pro_formula", rep))
  stop("unknown arm: ", arm)
}

# The two HMO arms were run under the formula condition only.
arms_for <- function(medium) {
  if (medium == "breast") return(c("base", "pro", "supp", "syn"))
  c("base", "pro", "supp", "syn", "hmo", "hmo_pro")
}

# ---- Reading -----------------------------------------------------------------------------------------------------
read_one <- function(arm, medium, rep, id) {
  f <- file.path(arm_dir(arm, medium, rep), paste0(id, ".rds"))
  if (!file.exists(f)) {
    warning("missing: ", f)
    return(NULL)
  }
  raw <- readRDS(f)$scfa_end
  mapped <- unname(name_map[as.character(raw$sub)])
  if (any(is.na(mapped))) {
    stop("unmapped product label in ", f, ": ",
         paste(unique(as.character(raw$sub)[is.na(mapped)]), collapse = ", "))
  }
  if (any(duplicated(mapped))) stop("duplicated product label after mapping in ", f)
  data.frame(arm = arm, medium = medium, rep = rep, ID = id, sub = mapped, value = as.numeric(raw$value),
             stringsAsFactors = FALSE)
}

rows <- list()
k <- 0
for (m in media) {
  for (a in arms_for(m)) {
    for (r in reps) {
      for (i in ids) {
        k <- k + 1
        rows[[k]] <- read_one(a, m, r, i)
      }
    }
  }
}
dat <- do.call(rbind, rows)

expected <- length(reps) * length(ids) * length(products) *
  (length(arms_for("breast")) + length(arms_for("formula")))
cat("rows read:", nrow(dat), "  expected:", expected, "  complete:", nrow(dat) == expected, "\n")
if (nrow(dat) != expected) {
  cat("cells present per arm and medium, by replicate:\n")
  print(table(paste(dat$arm, dat$medium), dat$rep))
  stop("The set is incomplete; resolve the missing files before reading anything into the result")
}

# ---- Wide layout, one row per medium, replicate, subject and product ---------------------------------------------
# The grid is built from the design rather than recovered from a pasted key, so an empty replicate suffix cannot be
# mistaken for a missing field.
wide <- expand.grid(sub = products, ID = ids, rep = reps, medium = media,
                    stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
wide$rep_lab <- rep_lab[match(wide$rep, reps)]
dat_key <- paste(dat$arm, dat$medium, dat$rep, dat$ID, dat$sub, sep = "\r")
for (a in all_arms) {
  idx <- match(paste(a, wide$medium, wide$rep, wide$ID, wide$sub, sep = "\r"), dat_key)
  wide[[a]] <- dat$value[idx]
}
cat("wide rows:", nrow(wide), "  expected:", length(products) * length(ids) * length(reps) * length(media), "\n")
cat("rows with a missing baseline value:", sum(is.na(wide$base)), "\n")
cat("rows with a missing strain arm value:", sum(is.na(wide$pro)), "\n")
cat("rows where the HMO arms are absent, which is the breast condition:", sum(is.na(wide$hmo)), "\n")
if (sum(is.na(wide$base)) > 0 || sum(is.na(wide$pro)) > 0) {
  stop("A baseline or strain arm cell is missing; the contrasts below would be formed on an incomplete grid")
}

# The HMO arms exist under formula only, so exactly half the grid should be missing them. Anything else means a
# formula cell failed to read and the HMO interaction below would be formed on a partial design.
n_half <- length(products) * length(ids) * length(reps)
cat("missing HMO cells equal to one medium of the grid:", sum(is.na(wide$hmo)) == n_half, "\n")
if (sum(is.na(wide$hmo)) != n_half || sum(is.na(wide$hmo_pro)) != n_half) {
  stop("The HMO arms are missing cells beyond the breast condition; resolve them before forming the interaction")
}

# ---- Contrasts ---------------------------------------------------------------------------------------------------
# Each single agent effect is the arm minus the baseline within the same replicate. A synergy term is the
# interaction contrast of its design, defined only where all four cells exist.
wide$eff_pro <- wide$pro - wide$base
wide$eff_supp <- wide$supp - wide$base
wide$eff_syn <- wide$syn - wide$base
wide$eff_hmo <- wide$hmo - wide$base
wide$eff_hmo_pro <- wide$hmo_pro - wide$base
wide$synergy <- wide$syn - wide$supp - wide$pro + wide$base
wide$synergy_hmo <- wide$hmo_pro - wide$hmo - wide$pro + wide$base
write.table(wide, "errbar_per_subject.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Per contrast summary ----------------------------------------------------------------------------------------
safe_min <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
safe_max <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_

# The range of a subject's five values, or NA when fewer than two are usable.
rep_range <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  max(x) - min(x)
}

# level_cols names the arm columns entering the contrast. The cancellation ratio is formed per subject and only
# then summarised, because each subject is the paired unit and a ratio of cohort medians is not the same quantity
# as the median of per subject ratios.
summarise_contrast <- function(col, label, level_cols) {
  out <- list()
  k <- 0
  for (m in media) {
    for (p in products) {
      s <- wide[wide$medium == m & wide$sub == p, ]
      if (!any(is.finite(s[[col]]))) next
      
      eff_range <- tapply(s[[col]], s$ID, rep_range)
      lvl_range <- sapply(ids, function(i) {
        rr <- sapply(level_cols, function(cc) rep_range(s[[cc]][s$ID == i]))
        safe_max(rr)
      })
      ratio <- ifelse(is.finite(eff_range[ids]) & is.finite(lvl_range) & lvl_range > 0,
                      eff_range[ids] / lvl_range, NA_real_)
      
      med_by_rep <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
      p_by_rep <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
      for (rl in rep_lab) {
        v <- s[[col]][s$rep_lab == rl]
        v <- v[is.finite(v)]
        if (length(v) < 3) next
        med_by_rep[rl] <- median(v)
        if (all(v == 0)) next
        p_by_rep[rl] <- tryCatch(wilcox.test(v, mu = 0, exact = FALSE)$p.value, error = function(e) NA_real_)
      }
      
      ref <- med_by_rep[["rep0"]]
      same_sign <- if (is.finite(ref)) sum(is.finite(med_by_rep) & sign(med_by_rep) == sign(ref)) else NA_integer_
      lo <- safe_min(med_by_rep)
      hi <- safe_max(med_by_rep)
      
      k <- k + 1
      out[[k]] <- data.frame(
        contrast = label,
        medium = m,
        sub = p,
        effect_rep0 = ref,
        effect_min_over_reps = lo,
        effect_max_over_reps = hi,
        interval_excludes_zero = if (is.finite(lo) && is.finite(hi)) !(lo <= 0 && hi >= 0) else NA,
        # An effect of exactly zero in every replicate is a result and not an unstable one, so it is marked
        # separately. Without this the structural zeros of the substrate only arm, which are the finding the
        # factorial rests on, would be listed alongside the effects no claim can be made about.
        effect_zero_throughout = isTRUE(all(med_by_rep[is.finite(med_by_rep)] == 0)),
        n_reps_same_sign = same_sign,
        n_reps_tested = sum(is.finite(med_by_rep)),
        cancellation = median(ratio, na.rm = TRUE),
        effect_range_median = median(eff_range, na.rm = TRUE),
        level_range_median = median(lvl_range, na.rm = TRUE),
        min_p = safe_min(p_by_rep),
        max_p = safe_max(p_by_rep),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

single <- rbind(
  summarise_contrast("eff_pro", "strain", c("pro", "base")),
  summarise_contrast("eff_supp", "nutrient", c("supp", "base")),
  summarise_contrast("eff_syn", "nutrient and strain", c("syn", "base")),
  summarise_contrast("eff_hmo", "HMO", c("hmo", "base")),
  summarise_contrast("eff_hmo_pro", "HMO and strain", c("hmo_pro", "base"))
)
syn <- rbind(
  summarise_contrast("synergy", "synergy, nutrient by strain", c("syn", "supp", "pro", "base")),
  summarise_contrast("synergy_hmo", "synergy, HMO by strain", c("hmo_pro", "hmo", "pro", "base"))
)

single <- single[order(single$contrast, single$medium, -abs(single$effect_rep0)), ]
syn <- syn[order(syn$contrast, syn$medium, -abs(syn$effect_rep0)), ]

# One word per row, so the written tables can be read without recomputing the classification.
add_verdict <- function(x) {
  x$verdict <- ifelse(x$effect_zero_throughout, "no effect in any replicate",
                      ifelse(is.na(x$interval_excludes_zero), "not assessable",
                             ifelse(x$interval_excludes_zero, "stable and non-zero", "interval straddles zero")))
  x
}
single <- add_verdict(single)
syn <- add_verdict(syn)

show_cols <- c("contrast", "medium", "sub", "effect_rep0", "effect_min_over_reps", "effect_max_over_reps",
               "verdict", "n_reps_same_sign", "n_reps_tested", "cancellation")
print(single[, show_cols], digits = 3)
write.table(single, "errbar_single_arm.txt", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n==================== synergy terms of the two factorial designs ====================\n")
cat("The nutrient by strain term is defined under both media. The HMO by strain term is defined under formula\n")
cat("only, since the HMO arms were run there.\n\n")
print(syn[, c(show_cols, "min_p", "max_p")], digits = 3)
write.table(syn, "errbar_synergy.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- The HMO by strain interaction, read on its own --------------------------------------------------------------
# This is the term Figure 5E to 5H rests on and the one the manuscript had no dispersion estimate for, so it is
# printed separately rather than left among the rows above.
hs <- syn[syn$contrast == "synergy, HMO by strain", ]
cat("\n==================== HMO by strain interaction, formula condition ====================\n")
cat("rows expected, one per product:", length(products), "  rows present:", nrow(hs), "\n\n")
print(hs[, c("sub", "effect_rep0", "effect_min_over_reps", "effect_max_over_reps", "verdict",
             "n_reps_same_sign", "n_reps_tested", "cancellation")], digits = 3, row.names = FALSE)

cat("\nproducts whose HMO by strain interval excludes zero in all five initialisations:\n")
print(hs$sub[!is.na(hs$interval_excludes_zero) & hs$interval_excludes_zero])
cat("\nproducts with no HMO by strain interaction in any initialisation:\n")
print(hs$sub[hs$effect_zero_throughout])
cat("\nproducts whose HMO by strain interval straddles zero, for which no interaction can be stated:\n")
print(hs$sub[hs$verdict == "interval straddles zero"])

# ---- The statements the manuscript needs -------------------------------------------------------------------------
both <- rbind(single, syn)

cat("\n==================== butyrate across every contrast ====================\n")
cat("The claim the nutrient factorial rests on is about butyrate, so these rows are the ones that matter.\n")
print(both[both$sub == "Butyrate", show_cols], digits = 3)

cat("\nverdict by contrast:\n")
print(table(both$contrast, both$verdict))

cat("\nkeeping the sign of replicate 0 in every replicate tested, by contrast:\n")
print(table(both$contrast, both$n_reps_same_sign == both$n_reps_tested, useNA = "ifany"))

cat("\ncontrasts with no effect in any of the five initialisations, which is a result and not instability:\n")
print(both[both$effect_zero_throughout, c("contrast", "medium", "sub")], row.names = FALSE)

cat("\nproducts whose interval straddles zero with non-zero endpoints, which no claim can be made about:\n")
z <- both[both$verdict == "interval straddles zero",
          c("contrast", "medium", "sub", "effect_rep0", "effect_min_over_reps", "effect_max_over_reps")]
print(z[order(-abs(z$effect_rep0)), ], digits = 3, row.names = FALSE)

cat("\nmedian cancellation ratio by contrast, read against 0 for a pairing that cancels the initialisation",
    "\nand about 1.4 for two arms behaving as if independent:\n")
print(round(tapply(both$cancellation, both$contrast, median, na.rm = TRUE), 3))

cat("\nReminder: every p value above carries the power of ten paired observations, not the forty the manuscript",
    "\nreports, so significance is not the criterion here. The interval and the sign are.\n")