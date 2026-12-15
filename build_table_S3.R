# ==================================================================================================================
# Extended Table S3: every retained ASV, the reconstruction assigned to it, and the reason where none was
#
# The published Table S3 listed only the 191 ASVs that carried a metabolic model, so a reader could not see what
# was left out. This builds the table over all 268 retained ASVs and records, for each of the 77 without a model,
# which of the three exclusion routes applied.
#
# The three routes were not stored when the assignment was first made, so they are reconstructed here from the
# evidence that is available:
#
#   no usable genus annotation     the taxonomy gives no genus that could be used to look for a reconstruction
#   no reconstruction for the taxon  a genus was available but no model of that genus entered the library
#   strain already assigned        a model of that genus did enter the library, so the candidates existed and this
#                                  ASV lost them to a more abundant ASV of the same genus under the one to one rule
#
# The counts the manuscript reports are 11, 44 and 22. The script stops if the reconstruction does not reproduce
# them, because a mismatch would mean the routes are not what the manuscript says they are. The most likely cause
# of a mismatch is the genus alias table of Table S2: the taxonomy carries SILVA genus names while the map carries
# the standardised names, so a genus such as Escherichia-Shigella matches only after the alias is applied.
#
# Run in the session that has already run the master script, which supplies count_data, raw_data, ASV_GEM_map,
# gem_dir and hmo_dir.
#
#   Needs: count_data, ASV_GEM_map, gem_dir, hmo_dir, and the taxonomy table named below
#   Writes: Supplementary_Table_S3_extended.txt
#   Run line by line.
# ==================================================================================================================

stopifnot(exists("count_data"), exists("ASV_GEM_map"), exists("hmo_dir"), exists("gem_dir"))

tax_file <- "/zfs/omics/personal/sli/qiime2_analysis/manual_blast/asv_268_with_taxonomy.tsv"
tax <- read.table(tax_file, sep = "\t", header = TRUE, row.names = 1, quote = "", comment.char = "")
cat("taxonomy rows:", nrow(tax), "  columns:", paste(colnames(tax), collapse = ", "), "\n")

asvs <- rownames(count_data)
cat("retained ASVs:", length(asvs), "  present in the taxonomy table:", sum(asvs %in% rownames(tax)), "\n")
if (!all(asvs %in% rownames(tax))) stop("An ASV of the count table is absent from the taxonomy table")

# ---- Abundance -----------------------------------------------------------------------------------------------
# Computed within the 268 retained ASVs, which is what the column header states. The shares quoted in the text,
# 1.12% and 98.70%, are fractions of all reads including the ASVs removed before this table, so the group sums
# printed below sit slightly above them.
rel <- sweep(as.matrix(count_data), 2, colSums(count_data), "/")
mean_rel <- rowMeans(rel)
n_det <- rowSums(count_data > 0)

# ---- Model assignment and its source -------------------------------------------------------------------------
# A file of gem_dir is named ASV<number>_<strain>.mat and the HMO-extended library names the same strain
# <strain>.mat, so stripping the prefix gives the name to look for in hmo_dir.
hmo_files <- list.files(hmo_dir, pattern = "\\.mat$")
gem_base <- sub("^ASV[0-9]+_", "", paste0(ASV_GEM_map$renamed_gem, ".mat"))
gem_base <- sub("\\.mat\\.mat$", ".mat", gem_base)
src <- ifelse(gem_base %in% hmo_files, "HMO-extended", "AGORA2")
cat("\nmodel source among the 191:\n")
print(table(src))
cat("the manuscript reports 119 HMO-extended and 72 AGORA2:",
    sum(src == "HMO-extended") == 119 && sum(src == "AGORA2") == 72, "\n")
if (sum(src == "HMO-extended") != 119) {
  cat("\nnames that did not match a file of hmo_dir, first 10:\n")
  print(head(gem_base[!gem_base %in% hmo_files], 10))
  cat("\nIf these look like strains that should be in the HMO library, the prefix strip or the file naming\n")
  cat("differs from the assumption above and the source column must not be used until it is resolved.\n")
}

# ---- The three exclusion routes -------------------------------------------------------------------------------
genus_col <- grep("genus", colnames(tax), ignore.case = TRUE, value = TRUE)[1]
if (is.na(genus_col)) stop("No genus column in the taxonomy table")
cat("\ngenus column:", genus_col, "\n")

genus_raw <- trimws(as.character(tax[asvs, genus_col]))
usable_genus <- !is.na(genus_raw) & nzchar(genus_raw) &
  !grepl("uncultured|unclassified|unidentified|metagenome|^NA$|^g__$", genus_raw, ignore.case = TRUE)

modelled <- asvs %in% ASV_GEM_map$ASV_ID
genus_in_library <- genus_raw %in% unique(ASV_GEM_map$Genus)

reason <- rep(NA_character_, length(asvs))
reason[!modelled & !usable_genus] <- "no usable genus annotation"
reason[!modelled & usable_genus & !genus_in_library] <- "no reconstruction for the taxon"
reason[!modelled & usable_genus & genus_in_library] <- "strain already assigned to a more abundant ASV"

cat("\nreconstructed exclusion routes:\n")
print(table(reason, useNA = "no"))
expected <- c("no usable genus annotation" = 11,
              "no reconstruction for the taxon" = 44,
              "strain already assigned to a more abundant ASV" = 22)
got <- table(reason)[names(expected)]
got[is.na(got)] <- 0
cat("\nmatches the counts reported in the manuscript:", all(got == expected), "\n")
if (!all(got == expected)) {
  cat("expected", paste(expected, collapse = " / "), " got", paste(got, collapse = " / "), "\n")
  cat("\nexcluded ASVs with a usable genus that is absent from the library, first 15:\n")
  print(head(data.frame(ASV = asvs, genus = genus_raw)[!modelled & usable_genus & !genus_in_library, ], 15))
  stop("The exclusion routes do not reproduce 11, 44 and 22; resolve this before the table is used")
}

# ---- Assemble ------------------------------------------------------------------------------------------------
idx <- match(asvs, ASV_GEM_map$ASV_ID)
out <- data.frame(
  ASV_ID = asvs,
  tax[asvs, , drop = FALSE],
  mean_relative_abundance_pct = round(100 * mean_rel, 5),
  samples_detected = n_det,
  modelled = ifelse(modelled, "yes", "no"),
  assigned_strain = ifelse(modelled, ASV_GEM_map$strain[idx], ""),
  standardised_genus = ifelse(modelled, ASV_GEM_map$Genus[idx], ""),
  model_file = ifelse(modelled, ASV_GEM_map$renamed_gem[idx], ""),
  model_source = ifelse(modelled, src[idx], ""),
  exclusion_reason = ifelse(modelled, "", reason),
  row.names = NULL,
  stringsAsFactors = FALSE
)
out <- out[order(-out$mean_relative_abundance_pct), ]

cat("\nrows:", nrow(out), "  modelled:", sum(out$modelled == "yes"),
    "  not modelled:", sum(out$modelled == "no"), "\n")
cat("summed mean relative abundance, modelled:",
    round(sum(out$mean_relative_abundance_pct[out$modelled == "yes"]), 2), "%  not modelled:",
    round(sum(out$mean_relative_abundance_pct[out$modelled == "no"]), 2), "%\n")
cat("median per subject share of the unmodelled ASVs:",
    round(100 * median(colSums(rel[!modelled, , drop = FALSE])), 3), "%\n")

print(head(out[, c("ASV_ID", "mean_relative_abundance_pct", "modelled", "assigned_strain",
                   "model_source", "exclusion_reason")], 10), row.names = FALSE)

write.table(out, "Supplementary_Table_S3_extended.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten Supplementary_Table_S3_extended.txt\n")
