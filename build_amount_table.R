# ==================================================================================================================
# Building the inoculum table from the measured relative abundances
#
# Each community is seeded with a fixed number of individuals drawn from the relative abundances measured for that
# infant. The count of a sequence variant is its relative abundance multiplied by the total and rounded, and any
# variant whose relative abundance is non-zero while its rounded count is zero is raised to one:
#
#   amount = round(rel * total)
#   amount[rel > 0 & amount == 0] = 1
#
# The floor matters for how the results are read. It means that **every** variant detected in an infant enters that
# infant's community, so the scaling imposes no detection threshold on which taxa are represented. What the total
# does determine is how many individuals each variant receives, and a variant present at one individual releases no
# measurable amount of a fermentation product.
#
# The floor was introduced during revision. The earlier version applied round() and then dropped any row whose
# counts summed to one or less across the cohort, which removed 42 of the 191 variants; the published figures were
# produced with that version.
#
# This script regenerates the published table at a total of 500, verifies cell by cell that it reproduces the file
# used in the simulations, and then writes the table for any further total requested. The verification is the point:
# without it the regenerated table could differ silently from the one the simulations actually read.
#
#   Needs: asv_rel_191_final.tsv, the relative abundances of the 191 modelled variants renormalised within that set,
#          and all_amount_data.txt, the published table at a total of 500
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

# Site specific: the relative abundance table lives outside the project directory
rel_file <- "/zfs/omics/personal/sli/qiime2_analysis/manual_blast/asv_rel_191_final.tsv"

# ---- Inputs ------------------------------------------------------------------------------------------------------
# all_amount_data.txt carries no header line for the row name column, so header and row names are given explicitly
published <- as.matrix(read.table("all_amount_data.txt", sep = "\t", check.names = FALSE))

# asv_rel_191_final.tsv carries no header line at all, so the sample names are taken from the published table in
# column order. Both files were written by the same pipeline in the same order.
rel <- read.table(rel_file, sep = "\t", header = FALSE, row.names = 1, check.names = FALSE)
if (!identical(sort(rownames(rel)), sort(rownames(published)))) {
  stop("The two files do not describe the same set of sequence variants")
}
rel <- as.matrix(rel[rownames(published), ])
colnames(rel) <- colnames(published)

cat("variants:", nrow(rel), "   subjects:", ncol(rel), "\n")
cat("relative abundances sum to one within each subject:",
    all(abs(colSums(rel) - 1) < 1e-9), "\n")

# ---- The rule ----------------------------------------------------------------------------------------------------
build <- function(total) {
  x <- round(rel * total)
  x[rel > 0 & x == 0] <- 1
  x
}

# ---- Verification against the published table --------------------------------------------------------------------
cat("\n==================== verification at a total of 500 ====================\n")
regenerated <- build(500)
agree <- all(published == regenerated)
cat("regenerated table matches the published file in every cell:", agree, "\n")
if (!agree) {
  d <- published - regenerated
  cat("cells that differ:", sum(d != 0), "   differences present:", paste(sort(unique(d[d != 0])), collapse = ", "), "\n")
  stop("The rule stated here does not reproduce the published table; do not use the output")
}
forced <- sum(rel > 0 & round(rel * 500) == 0)
cat("cells raised to one by the floor:", forced, "\n")
cat("column sums range from", min(colSums(published)), "to", max(colSums(published)),
    "rather than exactly 500, the excess being the number of cells raised per subject\n")
cat("variants receiving at least one individual somewhere:", sum(rowSums(published) > 0), "of", nrow(published), "\n")
cat("cells with a non-zero relative abundance but no individual:", sum(published == 0 & rel > 0),
    "   (zero, so the scaling imposes no detection threshold)\n")

# ---- Further totals ----------------------------------------------------------------------------------------------
for (total in c(5000)) {
  g <- build(total)
  out <- paste0("all_amount_data_", total, ".txt")
  cat("\n==================== total of", total, "====================\n")
  cat("column sums range from", min(colSums(g)), "to", max(colSums(g)),
      "   median", median(colSums(g)), "\n")
  cat("non-zero cells, against the table at 500:", sum(g > 0), "and", sum(published > 0),
      "   identical:", sum(g > 0) == sum(published > 0), "\n")
  cat("cells raised to one by the floor:", sum(rel > 0 & round(rel * total) == 0), "\n")
  
  # The simulation scripts read this file with read.table(sep = "\t", check.names = FALSE) and no header
  # argument, which treats the first column as row names only if the header line holds one field fewer than the
  # data lines. write.table must therefore be called without col.names = NA.
  write.table(g, file = out, sep = "\t", quote = FALSE)
  back <- read.table(out, sep = "\t", check.names = FALSE)
  cat("read back as the simulation scripts read it: dim", dim(back),
      "   class", class(back[[1]]),
      "   matches what was written:", all(as.matrix(back) == g), "\n")
  if (!identical(rownames(back), rownames(published)) || !identical(colnames(back), colnames(published))) {
    stop("Row or column names of ", out, " do not match the published table")
  }
  cat("written", out, "\n")
}