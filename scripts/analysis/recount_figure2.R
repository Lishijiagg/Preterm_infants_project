# ==================================================================================================================
# Figure 2A and 2B recomputed under the revised inoculum rule
#
# The published counts were produced under the earlier rule, which rounded the scaled relative abundance and then
# dropped every sequence variant whose count summed to no more than one across the whole cohort. That step removed
# 42 of the 191 variants, which is where the figure legend's 149 models comes from. Under the revised rule every
# variant with a non-zero relative abundance enters its community with at least one individual, so all 191 are
# available and every count in the first Results paragraph changes.
#
# Definitions are taken from the published script and left unchanged, so the new numbers are comparable with the
# old ones:
#   Figure 2A  the number of models in an infant's community is the number of rows of the inoculum table that are
#              non-zero in that infant's column
#   Figure 2B  a model counts as used in a group when its sequence variant is present in at least one member of
#              that group
#
# One defect of the published script is checked here rather than carried over: n_models_used was the length of a
# vector of strain names that had not been deduplicated, so a strain shared by two variants would have been counted
# twice. The check below reports whether that can happen in this library.
#
# The pairwise statistics are computed once, with the same rstatix calls the published script used, and that one
# object supplies both the values quoted in the text and the annotation drawn on the panel. Computing them twice
# would let the figure and the paragraph drift apart.
#
#   Needs: all_amount_data.txt, metadata.tsv, ASV_GEM_map_with_genus.txt
#   Writes: figure2_model_counts.txt, figure2_model_counts_stat.txt, figure2_venn_regions.txt,
#           Figures/Figure_2A.jpeg, Figures/Figure_2B.jpeg
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

library(ggplot2)
library(ggvenn)
library(ggpubr)
library(rstatix)

group_levels <- c("S-Preterm", "N-Preterm", "Term")
group_colors <- c("S-Preterm" = "red", "N-Preterm" = "orange", "Term" = "blue")

# Every figure of this work is written to one folder, so a rerun replaces the file the manuscript points at.
fig_dir <- "Figures"
dir.create(fig_dir, showWarnings = FALSE)

meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")
amt <- read.table("all_amount_data.txt", sep = "\t", check.names = FALSE)
map <- read.table("ASV_GEM_map_with_genus.txt", sep = "\t", header = TRUE)

cat("inoculum table:", nrow(amt), "variants x", ncol(amt), "subjects\n")
cat("subjects in the metadata:", nrow(meta), "\n")
cat("metadata rows present as columns of the inoculum table:",
    sum(rownames(meta) %in% colnames(amt)), "of", nrow(meta), "\n")
if (!all(rownames(meta) %in% colnames(amt))) stop("A subject of the metadata is absent from the inoculum table")

cat("variants with a non-zero count in at least one subject:", sum(rowSums(amt) > 0), "of", nrow(amt), "\n")
cat("column sums, range:", min(colSums(amt)), "to", max(colSums(amt)),
    " median:", median(colSums(amt)), "\n")

# ---- The deduplication defect of the published script ------------------------------------------------------------
cat("\nstrain names in the map:", nrow(map), "  distinct:", length(unique(map$strain)), "\n")
dup <- map$strain[duplicated(map$strain)]
if (length(dup)) {
  cat("strains carried by more than one sequence variant, which the published count would have counted twice:\n")
  print(sort(unique(dup)))
} else {
  cat("no strain is carried by more than one variant, so the published count was not inflated by this\n")
}

# ---- Figure 2A, models per infant --------------------------------------------------------------------------------
per_subject <- data.frame(
  ID = meta$ID,
  group = factor(meta$group, levels = group_levels),
  n_models = colSums(amt[, rownames(meta), drop = FALSE] > 0),
  row.names = NULL,
  stringsAsFactors = FALSE
)

cat("\nmodels per infant, median by group:\n")
print(tapply(per_subject$n_models, per_subject$group, median))
cat("\nmodels per infant, range by group:\n")
print(tapply(per_subject$n_models, per_subject$group, function(x) paste(min(x), "to", max(x))))
cat("\nsubjects per group:\n")
print(table(per_subject$group))

per_subject_stat <- rstatix::wilcox_test(per_subject, n_models ~ group, p.adjust.method = "none")
per_subject_stat <- rstatix::adjust_pvalue(per_subject_stat, method = "BH")
per_subject_stat <- rstatix::add_significance(per_subject_stat, "p.adj")
per_subject_stat <- rstatix::add_xy_position(per_subject_stat, x = "group", step.increase = 0.10)

cat("\npairwise Wilcoxon rank-sum tests on the number of models per infant, BH corrected:\n")
print(as.data.frame(per_subject_stat[, c("group1", "group2", "n1", "n2", "p", "p.adj", "p.adj.signif")]),
      digits = 3)

kw <- kruskal.test(n_models ~ group, data = per_subject)
cat("\nKruskal-Wallis across the three groups: p =", signif(kw$p.value, 3), "\n")

write.table(per_subject, "figure2_model_counts.txt", sep = "\t", quote = FALSE, row.names = FALSE)
# add_xy_position leaves a list column behind, which write.table cannot encode, so it is dropped on the way out.
stat_out <- as.data.frame(per_subject_stat)
stat_out <- stat_out[, !sapply(stat_out, is.list), drop = FALSE]
write.table(stat_out, "figure2_model_counts_stat.txt", sep = "\t", quote = FALSE, row.names = FALSE)

stat_sig <- per_subject_stat[per_subject_stat$p.adj < 0.05, ]
cat("\ncomparisons annotated on the panel:", nrow(stat_sig), "of", nrow(per_subject_stat), "\n")

fig2a <- ggplot(per_subject, aes(x = group, y = n_models, fill = group)) +
  geom_boxplot(width = 0.6, alpha = 1, outlier.size = 1) +
  scale_fill_manual(values = group_colors, name = "Group") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  ggpubr::stat_pvalue_manual(stat_sig, label = "p.adj.signif", tip.length = 0.01, size = 7) +
  theme_bw()+
  labs(title = "Number of metabolic models per individual community",
       x = "", y = "Models used")+
  theme(axis.text = element_text(size = 14), title = element_blank(),
        axis.title = element_text(size = 14),
        legend.position = 'none')
print(fig2a)
ggsave(file.path(fig_dir, "Figure_2A.jpeg"), fig2a, width = 5, height = 5, dpi = 600)

# ---- Figure 2B, overlap of the model sets of the three groups ----------------------------------------------------
# A model counts as used in a group when its variant is present in at least one member of that group. The strain
# names are deduplicated here, which the published script did not do.
used_by_group <- lapply(group_levels, function(g) {
  ids <- rownames(meta)[meta$group == g]
  present <- rownames(amt)[rowSums(amt[, ids, drop = FALSE]) > 0]
  unique(map$strain[map$ASV_ID %in% present])
})
names(used_by_group) <- group_levels

cat("\nmodels used per group:\n")
print(sapply(used_by_group, length))

# All seven regions of the three-set diagram, so the exclusive and shared counts can be read directly.
S <- used_by_group[["S-Preterm"]]
N <- used_by_group[["N-Preterm"]]
T3 <- used_by_group[["Term"]]
regions <- data.frame(
  region = c("S-Preterm only", "N-Preterm only", "Term only",
             "S-Preterm and N-Preterm only", "S-Preterm and Term only", "N-Preterm and Term only",
             "all three", "union", "library"),
  n = c(
    length(setdiff(S, union(N, T3))),
    length(setdiff(N, union(S, T3))),
    length(setdiff(T3, union(S, N))),
    length(setdiff(intersect(S, N), T3)),
    length(setdiff(intersect(S, T3), N)),
    length(setdiff(intersect(N, T3), S)),
    length(intersect(intersect(S, N), T3)),
    length(unique(c(S, N, T3))),
    length(unique(map$strain))
  ),
  stringsAsFactors = FALSE
)
cat("\nregions of the three-set diagram:\n")
print(regions, row.names = FALSE)
if (sum(regions$n[1:7]) != regions$n[regions$region == "union"]) {
  stop("The seven regions do not sum to the union; the set construction is wrong")
}
write.table(regions, "figure2_venn_regions.txt", sep = "\t", quote = FALSE, row.names = FALSE)

fig2b <- ggvenn(data = used_by_group, fill_color = unname(group_colors[group_levels]),
                stroke_size = 0.8, set_name_size = 4, text_size = 4.5)
print(fig2b)
ggsave(file.path(fig_dir, "Figure_2B.png"), fig2b, width = 5, height = 5, dpi = 600)

cat("\nThe figure legend's count of models entering at least one community is the union above, which replaces 149.\n")