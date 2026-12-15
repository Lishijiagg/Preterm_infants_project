# ==================================================================================================================
# Sensitivity of the simulated fermentation profile to initialisation
#
# BacArena draws a minimum and a maximum weight for every organism at random and scatters the inoculum at random
# across the grid, so the end point of one run reflects one particular initialisation. This script quantifies how
# far apart replicate runs of the same community fall when nothing changes except the random seed, and it reports
# that spread as the baseline against which a statement about absolute predicted concentrations has to be read.
#
# Design: ten preterm infants, selected by stratifying the within-group distribution of carbon-weighted baseline
# output, five replicates each, both media. Replicate 0 is the run used everywhere else in the manuscript
# (SEED_REP unset, so the seed is sum(utf8ToInt(ID)) + offset), and replicates 1 to 4 add SEED_REP to that sum.
# Including replicate 0 puts the noise baseline on the same footing as the intervention arms, which are all
# compared against that same run.
#
# Three quantities are reported per product, and none of them is sufficient on its own:
#   difference    the absolute difference between pairs of replicates, in mM, which is the quantity comparable to
#                 an intervention effect and the one that stays interpretable at any concentration
#   ratio         the absolute log2 ratio for the same pairs, which captures a swing between near zero and a
#                 measurable amount that a difference of the same size would not distinguish
#   state         the number of replicates out of five in which the product is present at all
#
# The ratio and the difference rank subjects differently, and that is the point rather than a nuisance. A subject
# whose concentration moves between near zero and a measurable amount shows a large ratio on a small difference,
# while a subject whose already high concentration moves by a large absolute amount shows the reverse. Classifying
# the spread per subject keeps both cases visible; collapsing to either quantity alone hides one of them. A product
# present in some replicates and absent in others carries no usable ratio at all, and the state count is then the
# only thing that can be said about it.
#
#   Needs: extracted_no_treat_{breast,formula}{,_s1,_s2,_s3,_s4}/<ID>.rds, id_list_reseed.txt
#   Writes: reseed_noise_amplitude.txt, reseed_noise_state.txt, reseed_noise_bias.txt,
#           reseed_noise_per_subject.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

reps <- c("", "_s1", "_s2", "_s3", "_s4")
media <- c("breast", "formula")
ids <- trimws(readLines("id_list_reseed.txt"))
ids <- ids[nzchar(ids)]
thresh <- 1e-6

# Replicate 0 carries an empty directory suffix, which cannot serve as a matrix dimension name, so the replicates
# are given separate labels and the suffix is mapped onto them by position wherever a label is needed.
rep_lab <- paste0("rep", seq_along(reps) - 1)

# The level at which an absolute difference starts to matter, chosen to sit at the order of magnitude of the
# intervention effects the manuscript reports, so that the classification below separates spread that could mask an
# effect from spread that could not.
diff_floor <- 1e-2

cat("subjects:", length(ids), "  replicates:", length(reps), "  media:", length(media), "\n")
cat(paste(ids, collapse = ", "), "\n")

# ---- Label normalisation -----------------------------------------------------------------------------------------
# The extracted tables mix cases and use two naming conventions for the lactate enantiomers. Without this step the
# per-subject tables do not line up and the pairing silently drops rows.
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

# ---- Reading -----------------------------------------------------------------------------------------------------
read_one <- function(medium, rep, id) {
  f <- file.path(paste0("extracted_no_treat_", medium, rep), paste0(id, ".rds"))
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
  data.frame(medium = medium, rep = rep, ID = id, sub = mapped, value = as.numeric(raw$value),
             stringsAsFactors = FALSE)
}

rows <- list()
k <- 0
for (m in media) {
  for (r in reps) {
    for (i in ids) {
      k <- k + 1
      rows[[k]] <- read_one(m, r, i)
    }
  }
}
dat <- do.call(rbind, rows)

expected <- length(media) * length(reps) * length(ids) * length(products)
cat("rows read:", nrow(dat), "  expected:", expected, "  complete:", nrow(dat) == expected, "\n")
if (nrow(dat) != expected) {
  cat("cells present per medium and replicate:\n")
  print(table(dat$medium, dat$rep))
  stop("The set is incomplete; resolve the missing files before reading anything into the result")
}
print(table(dat$sub))

# ---- Pairwise comparisons within a subject -----------------------------------------------------------------------
# Every pair of replicates in which the product is present in both contributes one difference and one ratio. With
# five replicates a subject contributes up to ten pairs, and the subject level summary is the median of those pairs.
pair_summary <- function(v) {
  v <- v[is.finite(v)]
  pos <- v[v > thresh]
  if (length(pos) < 2) {
    return(data.frame(n_present = length(pos), n_pairs = 0, med_abs_l2fc = NA_real_, max_abs_l2fc = NA_real_,
                      med_abs_diff = NA_real_, max_abs_diff = NA_real_))
  }
  cb <- combn(pos, 2)
  l <- abs(log2(cb[1, ] / cb[2, ]))
  ad <- abs(cb[1, ] - cb[2, ])
  data.frame(n_present = length(pos), n_pairs = length(l), med_abs_l2fc = median(l), max_abs_l2fc = max(l),
             med_abs_diff = median(ad), max_abs_diff = max(ad))
}

subj <- list()
k <- 0
for (m in media) {
  for (p in products) {
    for (i in ids) {
      v <- dat$value[dat$medium == m & dat$sub == p & dat$ID == i]
      k <- k + 1
      subj[[k]] <- cbind(data.frame(medium = m, sub = p, ID = i, stringsAsFactors = FALSE), pair_summary(v))
    }
  }
}
subj <- do.call(rbind, subj)

# ---- Product level summary ---------------------------------------------------------------------------------------
# median_abs_diff is the primary quantity, because it shares units with the intervention effects. median_fold is
# kept beside it to show that the two do not agree, and median_level gives the concentration the ratio is built on.
# The ninetieth percentile and the maximum of the ratio are written to the file for completeness and are not the
# quantities to quote, since both are set by a single subject.
amp <- list()
k <- 0
for (m in media) {
  for (p in products) {
    s <- subj[subj$medium == m & subj$sub == p, ]
    u <- s$med_abs_l2fc[!is.na(s$med_abs_l2fc)]
    k <- k + 1
    amp[[k]] <- data.frame(
      medium = m,
      sub = p,
      n_usable = length(u),
      median_abs_diff = if (length(u)) median(s$med_abs_diff, na.rm = TRUE) else NA_real_,
      max_abs_diff = if (length(u)) max(s$max_abs_diff, na.rm = TRUE) else NA_real_,
      median_level = median(dat$value[dat$medium == m & dat$sub == p]),
      median_fold = if (length(u)) 2^median(u) else NA_real_,
      median_abs_l2fc = if (length(u)) median(u) else NA_real_,
      p90_abs_l2fc = if (length(u)) as.numeric(quantile(u, 0.9)) else NA_real_,
      max_abs_l2fc = if (length(u)) max(s$max_abs_l2fc, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
amp <- do.call(rbind, amp)
amp <- amp[order(amp$medium, -amp$median_abs_diff), ]
print(amp[, c("medium", "sub", "n_usable", "median_abs_diff", "median_level", "median_fold")], digits = 3)
write.table(amp, "reseed_noise_amplitude.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Subject level classification of the spread ------------------------------------------------------------------
# A large ratio built on a negligible difference is not a statement about simulation noise, and the two quantities
# rank subjects differently, so the classification is made per subject rather than per product.
subj$kind <- ifelse(is.na(subj$med_abs_l2fc), "not usable",
                    ifelse(subj$med_abs_diff < diff_floor,
                           ifelse(subj$med_abs_l2fc > 2, "large ratio on a negligible difference", "stable"),
                           ifelse(subj$med_abs_l2fc > 2, "large ratio and large difference", "large difference at a modest ratio")))
cat("\nsubject level classification of the pairwise spread:\n")
print(table(subj$medium, subj$kind))
cat("\nthe same classification by product:\n")
print(table(subj$sub, subj$kind))
write.table(subj, "reseed_noise_per_subject.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- State: how often a product is present at all ----------------------------------------------------------------
# n_present runs from zero to five. Zero and five are stable outcomes, and anything between them means the product
# switched between absent and present across replicates of the same community.
state <- list()
k <- 0
for (m in media) {
  for (p in products) {
    s <- subj[subj$medium == m & subj$sub == p, ]
    tb <- table(factor(s$n_present, levels = 0:5))
    k <- k + 1
    state[[k]] <- data.frame(
      medium = m,
      sub = p,
      always_absent = as.integer(tb["0"]),
      present_1 = as.integer(tb["1"]),
      present_2 = as.integer(tb["2"]),
      present_3 = as.integer(tb["3"]),
      present_4 = as.integer(tb["4"]),
      always_present = as.integer(tb["5"]),
      n_switching = sum(as.integer(tb[c("1", "2", "3", "4")])),
      stringsAsFactors = FALSE
    )
  }
}
state <- do.call(rbind, state)
state <- state[order(state$medium, -state$n_switching), ]
print(state)
write.table(state, "reseed_noise_state.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Bias: does any replicate sit systematically high or low -----------------------------------------------------
# Dispersion between replicates is expected. A systematic shift is not, and would mean the seed is doing something
# other than reshuffling the initialisation. The Friedman test treats the subject as the block and the replicate as
# the treatment, and it is run only on products present in every replicate of every subject, since the test needs
# complete blocks. A null result here is what licenses the paired design used for the interventions, where common
# random numbers hold the initialisation fixed between the two arms.
bias <- list()
k <- 0
for (m in media) {
  for (p in products) {
    w <- dat[dat$medium == m & dat$sub == p, c("ID", "rep", "value")]
    mat <- matrix(NA_real_, nrow = length(ids), ncol = length(reps), dimnames = list(ids, rep_lab))
    for (j in seq_len(nrow(w))) mat[w$ID[j], rep_lab[match(w$rep[j], reps)]] <- w$value[j]
    keep <- apply(mat, 1, function(x) all(is.finite(x) & x > thresh))
    k <- k + 1
    if (sum(keep) < 3) {
      bias[[k]] <- data.frame(medium = m, sub = p, n_complete = sum(keep), statistic = NA_real_, p = NA_real_,
                              stringsAsFactors = FALSE)
      next
    }
    ft <- friedman.test(mat[keep, , drop = FALSE])
    bias[[k]] <- data.frame(medium = m, sub = p, n_complete = sum(keep),
                            statistic = as.numeric(ft$statistic), p = ft$p.value, stringsAsFactors = FALSE)
  }
}
bias <- do.call(rbind, bias)
bias$p.adj <- p.adjust(bias$p, method = "BH")
bias <- bias[order(bias$p), ]
print(bias, digits = 3)
write.table(bias, "reseed_noise_bias.txt", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nproducts with a systematic difference between replicates after BH correction:",
    sum(bias$p.adj < 0.05, na.rm = TRUE), "of", sum(!is.na(bias$p.adj)), "tested\n")
cat("smallest adjusted p:", if (any(!is.na(bias$p.adj))) min(bias$p.adj, na.rm = TRUE) else NA, "\n")