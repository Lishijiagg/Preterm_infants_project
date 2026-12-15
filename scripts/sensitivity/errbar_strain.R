# ==================================================================================================================
# Dispersion of the strain level response to HMO supplementation across initialisations
#
# Figure 5H reports the terminal abundance of each candidate intervention strain with HMO supplementation against
# its abundance without, under the formula medium. Two of the seven strains gain abundance and the other five do
# not, and that division is the one result in this work that agrees with knowledge which did not enter the models.
# It carried no uncertainty estimate, because the baseline replicate analysis looked only at fermentation products
# and the introduced strains are absent from the untreated arm by construction.
#
# Both arms were rerun under the four additional seeds the baseline already carried, so the ratio can be formed
# once per seed within a subject and its spread read off directly. The quantity is a ratio of cell counts in the
# hundreds, so the null value is one rather than zero and the interval is read against one.
#
# The introduced strains are identified by set difference against the untreated arm rather than by name matching.
# Several resident community members carry species names containing the same words as the introduced strains, so
# matching on the name picks up the wrong rows.
#
#   Needs: extracted_pro_formula{,_s1..s4}/<ID>.rds, extracted_hmo_pro_formula{,_s1..s4}/<ID>.rds,
#          extracted_no_treat_formula{,_s1..s4}/<ID>.rds, id_list_reseed.txt
#   Writes: errbar_strain_per_subject.txt, errbar_strain_ratio.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

reps <- c("", "_s1", "_s2", "_s3", "_s4")
rep_lab <- paste0("rep", seq_along(reps) - 1)
ids <- trimws(readLines("id_list_reseed.txt"))
ids <- ids[nzchar(ids)]

# VERIFY THIS AGAINST TABLE S23 BEFORE ANY NUMBER FROM THIS SCRIPT ENTERS THE MANUSCRIPT. The growth tables carry
# short codes and the mapping below was inferred from those codes, not read from the strain table.
strain_name <- c(
  PRO_BBIF = "Bifidobacterium bifidum",
  PRO_BINF = "Bifidobacterium longum subsp. infantis",
  PRO_BB12 = "Bifidobacterium animalis subsp. lactis BB-12",
  PRO_LGG = "Lacticaseibacillus rhamnosus GG",
  PRO_REU = "Limosilactobacillus reuteri",
  PRO_FER = "Limosilactobacillus fermentum",
  PRO_CBU = "Clostridium butyricum"
)

# ---- Reading -----------------------------------------------------------------------------------------------------
# growth is a long table of species, time, value and ID. The terminal time point is the largest value of time.
terminal_growth <- function(dir, id) {
  f <- file.path(dir, paste0(id, ".rds"))
  if (!file.exists(f)) {
    warning("missing: ", f)
    return(NULL)
  }
  g <- readRDS(f)$growth
  g$species <- as.character(g$species)
  g <- g[g$time == max(g$time), c("species", "value")]
  if (any(duplicated(g$species))) stop("duplicated species at the terminal time point in ", f)
  g
}

rows <- list()
k <- 0
introduced_seen <- list()
for (r in reps) {
  for (i in ids) {
    base <- terminal_growth(paste0("extracted_no_treat_formula", r), i)
    pro <- terminal_growth(paste0("extracted_pro_formula", r), i)
    hp <- terminal_growth(paste0("extracted_hmo_pro_formula", r), i)
    if (is.null(base) || is.null(pro) || is.null(hp)) next
    
    # The introduced strains are whatever the intervention arms hold and the untreated arm does not.
    intro <- union(setdiff(pro$species, base$species), setdiff(hp$species, base$species))
    introduced_seen[[paste(r, i)]] <- sort(intro)
    
    # A resident member displaced by the introduction would show up here and is worth knowing about.
    displaced <- setdiff(base$species, pro$species)
    if (length(displaced)) {
      cat("resident species absent from the probiotic arm of", i, "replicate", r, ":",
          paste(displaced, collapse = ", "), "\n")
    }
    
    for (s in intro) {
      k <- k + 1
      rows[[k]] <- data.frame(
        rep = r,
        ID = i,
        code = s,
        pro = if (s %in% pro$species) pro$value[pro$species == s] else 0,
        hmo_pro = if (s %in% hp$species) hp$value[hp$species == s] else 0,
        stringsAsFactors = FALSE
      )
    }
  }
}
dat <- do.call(rbind, rows)
dat$rep_lab <- rep_lab[match(dat$rep, reps)]

codes <- sort(unique(dat$code))
cat("\nintroduced strains found by set difference:", paste(codes, collapse = ", "), "\n")
cat("the same set in every subject and replicate:",
    length(unique(sapply(introduced_seen, paste, collapse = "|"))) == 1, "\n")
cat("rows read:", nrow(dat), "  expected:", length(reps) * length(ids) * length(codes), "\n")
if (nrow(dat) != length(reps) * length(ids) * length(codes)) {
  print(table(dat$code, dat$rep))
  stop("The set is incomplete; resolve the missing files before reading anything into the result")
}
unmapped <- setdiff(codes, names(strain_name))
if (length(unmapped)) {
  cat("codes with no entry in strain_name:", paste(unmapped, collapse = ", "), "\n")
  stop("Add the missing codes to strain_name, taking the names from Table S23")
}
dat$strain <- unname(strain_name[dat$code])

# The ratio is the quantity Figure 5H reports. The difference is kept beside it, since a ratio formed on a few
# cells is as uninformative here as a ratio of two small concentrations was for the fermentation products.
dat$ratio <- ifelse(dat$pro > 0, dat$hmo_pro / dat$pro, NA_real_)
dat$diff <- dat$hmo_pro - dat$pro
write.table(dat, "errbar_strain_per_subject.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Per strain summary ------------------------------------------------------------------------------------------
safe_min <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
safe_max <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_

out <- list()
k <- 0
for (cd in codes) {
  s <- dat[dat$code == cd, ]
  
  med_ratio <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
  med_pro <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
  med_hp <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
  p_by_rep <- setNames(rep(NA_real_, length(rep_lab)), rep_lab)
  for (rl in rep_lab) {
    v <- s[s$rep_lab == rl, ]
    if (nrow(v) < 3) next
    med_ratio[rl] <- median(v$ratio, na.rm = TRUE)
    med_pro[rl] <- median(v$pro)
    med_hp[rl] <- median(v$hmo_pro)
    if (all(v$diff == 0)) next
    p_by_rep[rl] <- tryCatch(wilcox.test(v$hmo_pro, v$pro, paired = TRUE, exact = FALSE)$p.value,
                             error = function(e) NA_real_)
  }
  
  lo <- safe_min(med_ratio)
  hi <- safe_max(med_ratio)
  ref <- med_ratio[["rep0"]]
  
  # Within subject spread of the ratio across the five initialisations, summarised across subjects.
  per_subj <- tapply(s$ratio, s$ID, function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 2) return(NA_real_)
    max(x) - min(x)
  })
  
  k <- k + 1
  out[[k]] <- data.frame(
    code = cd,
    strain = unname(strain_name[cd]),
    median_pro_rep0 = med_pro[["rep0"]],
    median_hmo_pro_rep0 = med_hp[["rep0"]],
    ratio_rep0 = ref,
    ratio_min_over_reps = lo,
    ratio_max_over_reps = hi,
    interval_excludes_one = if (is.finite(lo) && is.finite(hi)) !(lo <= 1 && hi >= 1) else NA,
    direction = if (is.finite(ref)) ifelse(ref > 1, "gain", ifelse(ref < 1, "loss", "none")) else NA,
    n_reps_same_side_of_one = if (is.finite(ref) && ref != 1) {
      sum(is.finite(med_ratio) & (med_ratio > 1) == (ref > 1))
    } else {
      NA_integer_
    },
    n_reps_tested = sum(is.finite(med_ratio)),
    within_subject_ratio_range_median = median(per_subj, na.rm = TRUE),
    min_p = safe_min(p_by_rep),
    max_p = safe_max(p_by_rep),
    stringsAsFactors = FALSE
  )
}
res <- do.call(rbind, out)
res <- res[order(-res$ratio_rep0), ]
print(res[, c("code", "strain", "median_pro_rep0", "median_hmo_pro_rep0", "ratio_rep0",
              "ratio_min_over_reps", "ratio_max_over_reps", "interval_excludes_one", "n_reps_same_side_of_one")], digits = 3)
write.table(res, "errbar_strain_ratio.txt", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nstrains whose interval excludes one in all five initialisations:\n")
print(res$code[!is.na(res$interval_excludes_one) & res$interval_excludes_one])
cat("\nstrains whose interval contains one, for which no gain or loss can be stated:\n")
print(res$code[!is.na(res$interval_excludes_one) & !res$interval_excludes_one])

cat("\nThe division Figure 5H reports holds across initialisations only if the strains taking up the HMO",
    "\nexchange reactions are the ones whose interval excludes one and lies above it, and the rest contain one.\n")
cat("\nReminder: these ten infants are the subset chosen for the initialisation analysis, so a p value here",
    "\ncarries the power of ten paired observations and is not comparable with the published one. The interval",
    "\nis the criterion.\n")