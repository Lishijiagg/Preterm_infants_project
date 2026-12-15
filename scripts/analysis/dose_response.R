# ==================================================================================================================
# Dose response of the personalised nutrient supplementation arms.
#
# Reads the extracted tables of the two control conditions and of the six supplementation conditions, and produces
# four things:
#
#   1. For each fermentation product and each medium, the change relative to the control at each of the three
#      targets, with a paired Wilcoxon test. The arms of a subject share their initialisation, so the pairing is
#      exact and the test needs no correction for initialisation noise.
#   2. For each subject, the target at which its output is highest and the increment the top target adds over the
#      middle one. A subject whose output rises with the amount supplied is limited by nutrient availability; a
#      subject whose output does not move is limited by the composition of its community. The distinction is made
#      per subject, which is what makes it an individual-level result.
#   3. The subjects whose output falls below the control, and whether they are drawn disproportionately from one
#      clinical group.
#   4. For those subjects, which product accounts for the fall.
#
# Totals are reported on two bases. The seven products differ in chain length, so the sum of their concentrations
# in mM is not a carbon balance: a shift of flux from lactate to acetate lowers the molar sum while raising the
# carbon flux, and a shift from formate to acetate does the opposite. The carbon weighted total is the quantity
# that answers whether fermentation increased, and it is the one the group comparison uses.
#
# Run line by line. Nothing here writes to the simulation directories.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

library(ggplot2)

# ---- Substance names ---------------------------------------------------------------------------------------------
# plotSubCurve with useNames = TRUE takes the metabolite name from whichever model of the community supplies it, and
# the AGORA2 reconstructions disagree on capitalisation and on the stereochemical convention. The same substance
# therefore appears under two names in different subjects, and merging on the raw name splits it in two with no
# error raised.
name_map <- c(
  "acetate" = "Acetate",
  "Acetate" = "Acetate",
  "but" = "Butyrate",
  "butyrate" = "Butyrate",
  "propionate" = "Propionate",
  "Propionate" = "Propionate",
  "Formate" = "Formate",
  "Succinate" = "Succinate",
  "(R)-lactate" = "D-lactate",
  "D-lactate" = "D-lactate",
  "(S)-lactate" = "L-lactate",
  "L-lactate" = "L-lactate")

scfa_levels <- c("Acetate", "Propionate", "Butyrate", "Formate", "Succinate", "D-lactate", "L-lactate")

# Carbon atoms per molecule, used for the carbon weighted total
carbon_n <- c(
  "Acetate" = 2,
  "Propionate" = 3,
  "Butyrate" = 4,
  "Formate" = 1,
  "Succinate" = 4,
  "D-lactate" = 3,
  "L-lactate" = 3)

# Below this a value is numerical residue rather than output
detect_floor <- 1e-6

# ---- Loader ------------------------------------------------------------------------------------------------------
load_scfa <- function(cond) {
  dir_path <- paste0("extracted_", cond)
  if (!dir.exists(dir_path)) stop("No such directory: ", dir_path)
  f <- list.files(dir_path, pattern = "^[A-Z].*\\.rds$", full.names = TRUE)
  if (length(f) == 0) stop("No extracted subject files in ", dir_path)
  parts <- vector("list", length(f))
  for (i in seq_along(f)) {
    d <- readRDS(f[i])$scfa_end
    if (nrow(d) == 0) next
    d$ID <- sub("\\.rds$", "", basename(f[i]))
    parts[[i]] <- d[, c("ID", "sub", "value")]
  }
  res <- do.call(rbind, parts)
  unknown <- setdiff(unique(res$sub), names(name_map))
  if (length(unknown) > 0) stop("Unmapped substance name in ", cond, ": ", paste(unknown, collapse = ", "))
  res$scfa <- factor(name_map[res$sub], levels = scfa_levels)
  key <- paste(res$ID, res$scfa)
  if (any(duplicated(key))) {
    stop("A subject carries two names for the same substance in ", cond,
         ", which the mapping would merge: ", paste(unique(key[duplicated(key)]), collapse = ", "))
  }
  res$sub <- NULL
  res
}

# ---- Assemble ----------------------------------------------------------------------------------------------------
ids_preterm <- readLines("id_list_preterm.txt")
doses <- c(1, 10, 100)

tab <- NULL
for (diet in c("breast", "formula")) {
  ctrl <- load_scfa(paste0("no_treat_", diet))
  ctrl <- ctrl[ctrl$ID %in% ids_preterm, ]
  ctrl$diet <- diet
  ctrl$dose <- 0
  tab <- rbind(tab, ctrl)
  for (d in doses) {
    s <- load_scfa(paste0("supp_", diet, "_d", d))
    s$diet <- diet
    s$dose <- d
    tab <- rbind(tab, s)
  }
}
tab$dose <- factor(tab$dose, levels = c(0, doses))
tab$carbon <- tab$value * carbon_n[as.character(tab$scfa)]

meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")
grp <- unique(meta[, c("ID", "group")])

# Every subject should appear once per medium, substance and target: 40 x 7 = 280
print(table(tab$diet, tab$dose))

# ---- 1. Cohort level change at each target -----------------------------------------------------------------------
wide <- reshape(tab[, c("ID", "diet", "scfa", "dose", "value")], direction = "wide",
                idvar = c("ID", "diet", "scfa"), timevar = "dose", v.names = "value")
names(wide) <- sub("^value\\.", "d", names(wide))

summary_rows <- NULL
for (diet in c("breast", "formula")) {
  for (s in scfa_levels) {
    w <- wide[wide$diet == diet & wide$scfa == s, ]
    if (nrow(w) == 0) next
    for (d in doses) {
      x <- w$d0
      y <- w[[paste0("d", d)]]
      ok <- is.finite(x) & is.finite(y)
      x <- x[ok]
      y <- y[ok]
      if (length(x) < 3) next
      # A ratio is reported only for the subjects whose control output is detectable
      pos <- x > detect_floor
      fold <- if (any(pos)) median(y[pos] / x[pos]) else NA_real_
      p <- NA_real_
      if (any(y != x)) p <- wilcox.test(y, x, paired = TRUE)$p.value
      summary_rows <- rbind(summary_rows, data.frame(
        diet = diet, scfa = s, dose = d, n = length(x),
        median_control = median(x), median_supp = median(y),
        median_fold = fold, n_with_control_output = sum(pos),
        n_gained = sum(x <= detect_floor & y > detect_floor),
        n_lost = sum(x > detect_floor & y <= detect_floor),
        p_paired = p, stringsAsFactors = FALSE))
    }
  }
}
summary_rows$p_adj <- p.adjust(summary_rows$p_paired, method = "BH")
print(summary_rows[summary_rows$scfa %in% c("Acetate", "Propionate", "Butyrate"), ])

# ---- 2. Per subject totals on both bases -------------------------------------------------------------------------
tot <- aggregate(cbind(value, carbon) ~ ID + diet + dose, data = tab, FUN = sum)
tot_wide <- reshape(tot, direction = "wide", idvar = c("ID", "diet"),
                    timevar = "dose", v.names = c("value", "carbon"))
names(tot_wide) <- sub("^value\\.", "mol_d", names(tot_wide))
names(tot_wide) <- sub("^carbon\\.", "c_d", names(tot_wide))

for (d in doses) {
  tot_wide[[paste0("mol_fold_", d)]] <- tot_wide[[paste0("mol_d", d)]] / tot_wide$mol_d0
  tot_wide[[paste0("c_fold_", d)]] <- tot_wide[[paste0("c_d", d)]] / tot_wide$c_d0
}

tot_wide$peak_dose <- apply(tot_wide[, c("c_d1", "c_d10", "c_d100")], 1,
                            function(v) c(1, 10, 100)[which.max(v)])
tot_wide$top_increment <- tot_wide$c_d100 / tot_wide$c_d10
tot_wide <- merge(tot_wide, grp, by = "ID", all.x = TRUE)

for (diet in c("breast", "formula")) {
  w <- tot_wide[tot_wide$diet == diet, ]
  cat("\n==== total fermentation output, ", diet, " ====\n", sep = "")
  for (d in doses) {
    m <- w[[paste0("mol_fold_", d)]]
    cc <- w[[paste0("c_fold_", d)]]
    cat("target ", d, " mM: molar fold median ", round(median(m, na.rm = TRUE), 3),
        " (", round(min(m, na.rm = TRUE), 3), " to ", round(max(m, na.rm = TRUE), 3), ")",
        "   carbon fold median ", round(median(cc, na.rm = TRUE), 3),
        " (", round(min(cc, na.rm = TRUE), 3), " to ", round(max(cc, na.rm = TRUE), 3), ")\n", sep = "")
  }
  cat("target at which the carbon weighted output peaks: ")
  print(table(w$peak_dose))
  cat("increment of 100 mM over 10 mM on carbon, median ",
      round(median(w$top_increment, na.rm = TRUE), 3), "\n", sep = "")
}

# ---- 3. Subjects whose output falls, and their clinical group -----------------------------------------------------
cat("\n================ subjects below the control ================\n")
for (diet in c("breast", "formula")) {
  w <- tot_wide[tot_wide$diet == diet, ]
  cat("\n==== ", diet, " ====\n", sep = "")
  for (d in doses) {
    cat("target ", d, " mM: below control on molar ", sum(w[[paste0("mol_fold_", d)]] < 1, na.rm = TRUE),
        " / ", nrow(w), ", on carbon ", sum(w[[paste0("c_fold_", d)]] < 1, na.rm = TRUE),
        " / ", nrow(w), "\n", sep = "")
  }
  # The group comparison uses the carbon weighted total at the lowest target
  w$down <- w$c_fold_1 < 1
  tb <- table(factor(w$group, levels = c("S-Preterm", "N-Preterm")), w$down)
  print(tb)
  if (min(dim(tb)) == 2) print(fisher.test(tb))
  dn <- w[w$down, c("ID", "group", "mol_fold_1", "c_fold_1", "c_fold_10", "c_fold_100")]
  if (nrow(dn) > 0) {
    print(dn[order(dn$c_fold_1), ], row.names = FALSE)
  }
}

# ---- 4. Which product accounts for the fall ----------------------------------------------------------------------
down_pairs <- tot_wide[which(tot_wide$c_fold_1 < 1), c("ID", "diet")]
if (nrow(down_pairs) > 0) {
  sel <- tab[tab$dose %in% c(0, 1), ]
  sel$pair <- paste(sel$ID, sel$diet)
  sel <- sel[sel$pair %in% paste(down_pairs$ID, down_pairs$diet), ]
  sp <- reshape(sel[, c("ID", "diet", "scfa", "dose", "carbon")], direction = "wide",
                idvar = c("ID", "diet", "scfa"), timevar = "dose", v.names = "carbon")
  names(sp) <- sub("^carbon\\.", "c_d", names(sp))
  sp$delta_carbon <- sp$c_d1 - sp$c_d0
  sp <- sp[order(sp$diet, sp$ID, -abs(sp$delta_carbon)), ]
  cat("\n================ carbon change per product, subjects below the control ================\n")
  print(sp, row.names = FALSE)
  # The product carrying the largest negative change in each subject
  worst <- NULL
  for (p in unique(paste(sp$ID, sp$diet))) {
    q <- sp[paste(sp$ID, sp$diet) == p, ]
    q <- q[which.min(q$delta_carbon), ]
    worst <- rbind(worst, q)
  }
  cat("\nproduct carrying the largest carbon loss in each subject:\n")
  print(table(worst$scfa))
  write.table(sp, file = "dose_response_decrease_by_product.txt",
              sep = "\t", row.names = FALSE, quote = FALSE)
}

# ---- 5. Output ---------------------------------------------------------------------------------------------------
write.table(summary_rows, file = "dose_response_by_product.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(tot_wide, file = "dose_response_by_subject.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- 6. Figure ---------------------------------------------------------------------------------------------------
# The target is drawn as an ordered category because the control is a zero and does not sit on a log axis.
# size rather than linewidth, so that the script also runs under ggplot2 before 3.4
plot_dat <- tab[tab$scfa %in% c("Acetate", "Propionate", "Butyrate", "Formate"), ]
plot_dat$diet <- factor(plot_dat$diet, levels = c("breast", "formula"),
                        labels = c("Breast milk", "Formula"))

p <- ggplot(plot_dat, aes(x = dose, y = value, group = ID)) +
  geom_line(colour = "grey70", size = 0.3, alpha = 0.6) +
  stat_summary(aes(group = 1), fun = median, geom = "line", colour = "firebrick", size = 1) +
  stat_summary(aes(group = 1), fun = median, geom = "point", colour = "firebrick", size = 2) +
  facet_grid(scfa ~ diet, scales = "free_y") +
  labs(x = "Supplement target before absorption (mM)", y = "Concentration at the final time step (mM)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

dir.create("Figures", showWarnings = FALSE)
ggsave("Figures/dose_response.jpeg", p, dpi = 600, width = 16, height = 20, units = "cm")

cat("\nWritten dose_response_by_product.txt, dose_response_by_subject.txt,",
    "dose_response_decrease_by_product.txt and Figures/dose_response.jpeg\n")