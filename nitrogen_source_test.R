# ==================================================================================================================
# Does the fall in carbon output at the lowest supplement target track the nitrogen content of the supplement set?
#
# The competition hypothesis is not supported: in the subjects whose carbon output falls the community is already at
# the arena cap and its composition barely moves, so the fall happens inside the cells rather than between them. In
# a flux balance model a cell secretes acetate, formate and lactate when its carbon uptake exceeds what biosynthesis
# and respiration can absorb. Supplying amino acids, peptides and nucleosides removes much of the need to build
# those compounds from sugar, so carbon can go to biomass instead of to overflow products. If that is the mechanism,
# the fall should be strongest in the subjects whose supplement set is richest in nitrogen sources.
#
# The classification is by the construction of the exchange reaction identifier, which is reliable for amino acids
# and for the concatenated peptide identifiers of AGORA2 and leaves everything else unclassified. The unclassified
# set is printed in full, so that a nitrogen source the pattern missed can be seen rather than assumed absent.
#
#   Needs: breast_supplement_mets.rds, formula_supplement_mets.rds, dose_response_by_subject.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

aa3 <- c("ala", "arg", "asn", "asp", "cys", "gln", "glu", "gly", "his", "ile",
         "leu", "lys", "met", "phe", "pro", "ser", "thr", "trp", "tyr", "val")

# Peptide identifiers that do not follow the concatenation of three letter codes
peptide_extra <- c("cgly", "gthrd", "gthox", "LalaDgluMdap", "LalaLglu", "LalaLgluLys")

# Nucleosides, deoxynucleosides and free bases. These carry nitrogen and also spare the ring, so they are counted
# separately and the correlation is reported with and without them.
nucleo <- c("adn", "cytd", "gsn", "ins", "thymd", "uri", "duri", "dad_2", "dcyt", "dgsn",
            "hxan", "xan", "ade", "gua", "csn", "thym", "ura", "din", "dgua", "dura")

core <- function(rxn) {
  x <- sub("^EX_", "", rxn)
  sub("\\(e\\)$", "", x)
}

is_amino_acid <- function(rxn) {
  b <- core(rxn)
  b <- sub("_(L|D)$", "", b)
  b %in% aa3
}

is_peptide <- function(rxn) {
  b <- core(rxn)
  if (b %in% peptide_extra) return(TRUE)
  if (!grepl("^[a-z]+$", b)) return(FALSE)
  n <- nchar(b)
  if (n == 6) {
    return(substr(b, 1, 3) %in% aa3 && substr(b, 4, 6) %in% aa3)
  }
  if (n == 9) {
    return(substr(b, 1, 3) %in% aa3 && substr(b, 4, 6) %in% aa3 && substr(b, 7, 9) %in% aa3)
  }
  FALSE
}

is_nucleoside <- function(rxn) core(rxn) %in% nucleo

classify <- function(rxns) {
  aa <- vapply(rxns, is_amino_acid, logical(1))
  pep <- vapply(rxns, is_peptide, logical(1))
  nuc <- vapply(rxns, is_nucleoside, logical(1))
  out <- rep("other", length(rxns))
  out[nuc] <- "nucleoside"
  out[pep] <- "peptide"
  out[aa] <- "amino_acid"
  out
}

# ---- Per subject composition of the supplement set ---------------------------------------------------------------
rows <- NULL
unclassified <- character(0)
for (diet in c("breast", "formula")) {
  mets <- readRDS(paste0(diet, "_supplement_mets.rds"))
  for (id in names(mets)) {
    r <- mets[[id]]
    if (length(r) == 0) next
    cl <- classify(r)
    unclassified <- c(unclassified, r[cl == "other"])
    n_total <- length(r)
    n_aa <- sum(cl == "amino_acid")
    n_pep <- sum(cl == "peptide")
    n_nuc <- sum(cl == "nucleoside")
    rows <- rbind(rows, data.frame(
      ID = id, diet = diet, n_total = n_total,
      n_amino_acid = n_aa, n_peptide = n_pep, n_nucleoside = n_nuc,
      n_other = sum(cl == "other"),
      frac_aa_pep = (n_aa + n_pep) / n_total,
      frac_aa_pep_nuc = (n_aa + n_pep + n_nuc) / n_total,
      stringsAsFactors = FALSE))
  }
}

cat("\n==================== composition of the supplement sets ====================\n")
for (diet in c("breast", "formula")) {
  r <- rows[rows$diet == diet, ]
  cat("\n", diet, ", n = ", nrow(r), "\n", sep = "")
  cat("  set size            median ", median(r$n_total),
      " (", min(r$n_total), " to ", max(r$n_total), ")\n", sep = "")
  cat("  amino acids         median ", median(r$n_amino_acid), "\n", sep = "")
  cat("  peptides            median ", median(r$n_peptide), "\n", sep = "")
  cat("  nucleosides         median ", median(r$n_nucleoside), "\n", sep = "")
  cat("  unclassified        median ", median(r$n_other), "\n", sep = "")
  cat("  amino acids and peptides as a fraction, median ",
      round(median(r$frac_aa_pep), 3), "\n", sep = "")
}

cat("\nmost frequent unclassified identifiers, for inspection:\n")
print(head(sort(table(unclassified), decreasing = TRUE), 30))

# ---- Join the carbon response ------------------------------------------------------------------------------------
w <- read.table("dose_response_by_subject.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
dat <- merge(rows, w[, c("ID", "diet", "group", "c_fold_1", "c_fold_10", "c_fold_100")],
             by = c("ID", "diet"), all.x = TRUE)
dat <- dat[!is.na(dat$c_fold_1), ]

# ---- Is the nitrogen fraction itself different between the clinical groups? ---------------------------------------
cat("\n==================== nitrogen fraction by clinical group ====================\n")
for (diet in c("breast", "formula")) {
  d <- dat[dat$diet == diet, ]
  cat("\n", diet, "\n", sep = "")
  print(tapply(d$frac_aa_pep, d$group, function(v) round(c(median = median(v), n = length(v)), 3)))
  g <- unique(d$group)
  if (length(g) == 2) {
    print(wilcox.test(frac_aa_pep ~ group, data = d))
  }
}

# ---- Correlation with the carbon response ------------------------------------------------------------------------
cat("\n==================== nitrogen fraction against the carbon response at 1 mM ====================\n")
for (diet in c("breast", "formula")) {
  d <- dat[dat$diet == diet, ]
  cat("\n---- ", diet, ", all subjects, n = ", nrow(d), " ----\n", sep = "")
  for (v in c("frac_aa_pep", "frac_aa_pep_nuc", "n_amino_acid", "n_peptide", "n_total")) {
    ct <- suppressWarnings(cor.test(d[[v]], d$c_fold_1, method = "spearman"))
    cat(sprintf("%-18s rho = %7.3f   p = %.4g\n", v, ct$estimate, ct$p.value))
  }
  # All the subjects whose output falls are in one group, so the correlation is also taken within that group, where
  # it cannot be produced by a difference between the groups
  ds <- d[d$group == "S-Preterm", ]
  if (nrow(ds) >= 6) {
    cat("---- ", diet, ", S-Preterm only, n = ", nrow(ds), " ----\n", sep = "")
    for (v in c("frac_aa_pep", "frac_aa_pep_nuc", "n_amino_acid", "n_peptide", "n_total")) {
      ct <- suppressWarnings(cor.test(ds[[v]], ds$c_fold_1, method = "spearman"))
      cat(sprintf("%-18s rho = %7.3f   p = %.4g\n", v, ct$estimate, ct$p.value))
    }
  }
}

# ---- The subjects whose output falls, with their set composition --------------------------------------------------
cat("\n==================== subjects whose carbon output falls ====================\n")
dn <- dat[dat$c_fold_1 < 1, c("ID", "diet", "group", "c_fold_1", "n_total",
                              "n_amino_acid", "n_peptide", "n_nucleoside", "frac_aa_pep")]
print(dn[order(dn$diet, dn$c_fold_1), ], row.names = FALSE)

cat("\nfor comparison, the five subjects with the largest rise in each medium\n")
for (diet in c("breast", "formula")) {
  d <- dat[dat$diet == diet, ]
  d <- d[order(-d$c_fold_1), ]
  print(head(d[, c("ID", "diet", "group", "c_fold_1", "n_total",
                   "n_amino_acid", "n_peptide", "n_nucleoside", "frac_aa_pep")], 5),
        row.names = FALSE)
}

write.table(dat, file = "nitrogen_source_test.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten nitrogen_source_test.txt\n")
