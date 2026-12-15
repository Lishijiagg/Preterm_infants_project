# ==================================================================================================================
# Sensitivity of the trait composition of the simulated communities to the within-genus strain assignment
#
# Each modelled ASV was assigned a reconstruction by comparing its sequence against the available genomes and
# combining that with the taxonomic annotation. A 16S fragment does not resolve strains within a species, and for
# many of the modelled ASVs it does not resolve the species either, so the choice among the candidate
# reconstructions of a genus is not constrained by the sequence evidence. Within a genus the reaction content
# relevant to this study can differ completely between candidates. Two instances:
#
#   Bifidobacterium longum subsp. infantis carries eight HMO exchange reactions, Bifidobacterium animalis subsp.
#   lactis carries none.
#
#   Faecalibacterium prausnitzii L2-6 carries a butyrate exchange reaction, whereas the Faecalibacterium sp.
#   reconstructions assigned to two subjects do not.
#
# The assignment is therefore replaced here by a random permutation within each genus, repeated n_draws times, and
# three results of the study are recomputed under each permutation:
#
#   1. the number of the eight quantified HMO exchange reactions carried by at least one member of each community
#   2. the four-category gradient obtained by grouping subjects on the presence of Bifidobacterium and Bacteroidota
#   3. the proportion of subjects whose community contains at least one organism able to carry butyrate flux, and
#      the group difference in that proportion
#
# All three are determined by model content and community composition alone, so no simulation is required.
#
# Two scopes are run, because how far the sequence evidence constrains the assignment is itself uncertain:
#
#   genus_level   only the ASVs without a species-level annotation are permuted, and the reconstructions held by
#                 species-level ASVs of the same genus are withheld from the pool. This is the narrower reading:
#                 it assumes the species was resolved wherever an annotation exists.
#   all_within    every ASV of a genus is permuted, on the grounds that a 16S fragment does not resolve strains
#                 even within a correctly identified species. This is the conservative reading.
#
# The candidate pool is the set of reconstructions retained for this study, not the whole of AGORA2. The pool is
# therefore the reconstructions that the assignment could have exchanged between the ASVs of a genus, which is the
# quantity the concern is about, and the result does not speak to reconstructions of those genera that were never
# retrieved. That restriction is stated with the result.
#
#   Usage: Rscript sensitivity_strain_assignment.R
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
library(sybil)

setwd("~/personal/sli/New_BacArena_project/")

n_draws = 100
seed = 20261029
tax_file = "/zfs/omics/personal/sli/qiime2_analysis/manual_blast/asv_268_with_taxonomy.tsv"

hmo_reactions = c("2'-FL" = "EX_2fuclac(e)", "3'-FL" = "EX_3fuclac(e)",
                  "DFL" = "EX_dfuclac(e)", "LDFT" = "EX_lacdfucttr(e)",
                  "LNT" = "EX_lacnttr(e)", "LNnT" = "EX_lacnnttr(e)",
                  "6'-SL" = "EX_6slac(e)", "3'-SL" = "EX_3slac(e)")
but_reaction = "EX_but(e)"
traits_wanted = c(unname(hmo_reactions), but_reaction)

dir.create("sensitivity", showWarnings = FALSE)

# ---- Input -------------------------------------------------------------------------------------------------------
meta = read.table("metadata.tsv", header = TRUE, row.names = 1, sep = '\t')
amt = read.table('all_amount_data.txt', sep = '\t', check.names = FALSE)
ASV_GEM_map = read.table('ASV_GEM_map_with_genus.txt', sep = '\t', header = TRUE, row.names = 1)

tax = read.table(tax_file, sep = '\t', header = TRUE, row.names = 1,
                 check.names = FALSE, quote = '', comment.char = '')

species_col = grep("species", colnames(tax), ignore.case = TRUE, value = TRUE)[1]
if (is.na(species_col)) stop("No species column found in ", tax_file)

species_level = rownames(tax)[!is.na(tax[[species_col]]) &
                                nzchar(trimws(as.character(tax[[species_col]]))) &
                                !grepl("^(NA|unclassified|uncultured|sp\\.?)$",
                                       trimws(as.character(tax[[species_col]])), ignore.case = TRUE)]
genus_level_asv = setdiff(ASV_GEM_map$ASV_ID, species_level)

cat("annotation level of the ", nrow(ASV_GEM_map), " modelled ASVs\n", sep = '')
cat("  species level: ", length(intersect(ASV_GEM_map$ASV_ID, species_level)), "\n", sep = '')
cat("  genus level:   ", length(intersect(ASV_GEM_map$ASV_ID, genus_level_asv)), "\n", sep = '')

# ---- Candidate pool and its trait content ------------------------------------------------------------------------
# The reconstructions are taken from the object the simulations themselves use, so the pool is exactly the set of
# models in play and no .mat file has to be read again.
GEMs = readRDS('all_GEMs_raw.rds')

pool_names = ASV_GEM_map$renamed_gem
missing_models = setdiff(pool_names, names(GEMs))
if (length(missing_models) > 0) {
  stop("Reconstructions named in ASV_GEM_map are absent from all_GEMs_raw.rds: ",
       paste(head(missing_models, 5), collapse = ", "))
}

pool_traits = matrix(FALSE, nrow = length(pool_names), ncol = length(traits_wanted),
                     dimnames = list(pool_names, traits_wanted))
for (nm in pool_names) {
  pool_traits[nm, ] = traits_wanted %in% GEMs[[nm]]@react_id
}
rm(GEMs)
gc(verbose = FALSE)

pool_genus = setNames(ASV_GEM_map$Genus, ASV_GEM_map$renamed_gem)
pool_by_genus = split(names(pool_genus), pool_genus)

# How much freedom each genus actually has. A genus with one reconstruction, or one whose candidates all carry the
# same traits, cannot change any result however the permutation falls.
cat("\n================ candidate pool by genus ================\n")
pool_report = NULL
for (g in names(pool_by_genus)) {
  cand = pool_by_genus[[g]]
  ids_all = ASV_GEM_map$ASV_ID[ASV_GEM_map$Genus == g]
  ids_gl = intersect(ids_all, genus_level_asv)
  held = ASV_GEM_map$renamed_gem[ASV_GEM_map$Genus == g &
                                   ASV_GEM_map$ASV_ID %in% species_level]
  n_rep = nrow(unique(pool_traits[cand, , drop = FALSE]))
  pool_report = rbind(pool_report, data.frame(
    genus = g, n_asv = length(ids_all), n_genus_level = length(ids_gl),
    n_candidates = length(cand), n_free_candidates = length(setdiff(cand, held)),
    n_distinct_trait_sets = n_rep,
    carries_but = sum(pool_traits[cand, but_reaction]),
    carries_any_hmo = sum(rowSums(pool_traits[cand, unname(hmo_reactions), drop = FALSE]) > 0),
    stringsAsFactors = FALSE))
}
pool_report = pool_report[order(-pool_report$n_distinct_trait_sets, -pool_report$n_asv), ]
print(pool_report[pool_report$n_distinct_trait_sets > 1, ], row.names = FALSE)
cat("\ngenera whose candidates all carry identical traits, and which therefore cannot change any result: ",
    sum(pool_report$n_distinct_trait_sets <= 1), " of ", nrow(pool_report), "\n", sep = '')

# ---- One assignment ----------------------------------------------------------------------------------------------
base_assign = setNames(ASV_GEM_map$renamed_gem, ASV_GEM_map$ASV_ID)

draw_assignment = function(randomise = TRUE, scope = "genus_level") {
  assign_v = base_assign
  if (!randomise) return(assign_v)
  
  for (g in names(pool_by_genus)) {
    cand = pool_by_genus[[g]]
    if (scope == "all_within") {
      ids = ASV_GEM_map$ASV_ID[ASV_GEM_map$Genus == g]
    } else {
      ids = ASV_GEM_map$ASV_ID[ASV_GEM_map$Genus == g & ASV_GEM_map$ASV_ID %in% genus_level_asv]
      held = ASV_GEM_map$renamed_gem[ASV_GEM_map$Genus == g &
                                       ASV_GEM_map$ASV_ID %in% species_level]
      cand = setdiff(cand, held)
    }
    if (length(ids) < 2 || length(cand) < length(ids)) next
    assign_v[ids] = sample(cand, length(ids), replace = FALSE)
  }
  assign_v
}

# ---- Trait composition of each community under one assignment ----------------------------------------------------
community_traits = function(assign_v) {
  hmo_n = sapply(colnames(amt), function(s) {
    asv = rownames(amt)[amt[, s] > 0]
    m = unname(assign_v[asv])
    m = m[m %in% rownames(pool_traits)]
    if (length(m) == 0) return(0L)
    sum(colSums(pool_traits[m, unname(hmo_reactions), drop = FALSE]) > 0)
  })
  
  but_cells = sapply(colnames(amt), function(s) {
    asv = rownames(amt)[amt[, s] > 0]
    m = unname(assign_v[asv])
    ok = m %in% rownames(pool_traits)
    if (!any(ok)) return(0L)
    cap = pool_traits[m[ok], but_reaction]
    sum(amt[asv[ok][cap], s])
  })
  
  list(hmo_n = hmo_n, but_cells = but_cells)
}

# ---- Quadrant grouping -------------------------------------------------------------------------------------------
# The quadrant depends on which genera are present, not on which strain was chosen, so it is fixed across draws
genus_cells = function(genera) {
  asv = ASV_GEM_map$ASV_ID[ASV_GEM_map$Genus %in% genera]
  asv = intersect(asv, rownames(amt))
  if (length(asv) == 0) return(setNames(rep(0, ncol(amt)), colnames(amt)))
  colSums(amt[asv, , drop = FALSE])
}

bif_cells = genus_cells("Bifidobacterium")
bac_cells = genus_cells(c("Bacteroides", "Parabacteroides"))

quad = factor(ifelse(bif_cells > 0 & bac_cells > 0, "Both",
                     ifelse(bif_cells > 0 & bac_cells == 0, "Bifidobacterium only",
                            ifelse(bif_cells == 0 & bac_cells > 0, "Bacteroidota only", "Neither"))),
              levels = c("Neither", "Bacteroidota only", "Bifidobacterium only", "Both"))

grp = meta$group[match(colnames(amt), rownames(meta))]
is_term = grp == "Term"

but_table = function(cells) {
  cap = cells > 0
  matrix(c(sum(cap & is_term), sum(cap & !is_term),
           sum(!cap & is_term), sum(!cap & !is_term)),
         nrow = 2, byrow = TRUE,
         dimnames = list(c("capable", "absent"), c("Term", "Preterm")))
}

# ---- Run both scopes ---------------------------------------------------------------------------------------------
observed = community_traits(draw_assignment(randomise = FALSE))
but_obs_tab = but_table(observed$but_cells)
but_obs_p = fisher.test(but_obs_tab)$p.value

cat("\n================ observed assignment ================\n")
print(but_obs_tab)
cat("Fisher p = ", signif(but_obs_p, 3), "\n", sep = '')
cat("HMO repertoire by quadrant, median: ")
print(tapply(observed$hmo_n, quad, median, na.rm = TRUE))

results = list()
for (scope in c("genus_level", "all_within")) {
  set.seed(seed)
  draws = lapply(seq_len(n_draws), function(i) community_traits(draw_assignment(TRUE, scope)))
  
  quad_mat = t(sapply(draws, function(d) tapply(d$hmo_n, quad, median, na.rm = TRUE)))
  quad_mat = quad_mat[, levels(quad), drop = FALSE]
  
  hmo_summary = data.frame(
    quadrant = levels(quad),
    observed = as.numeric(tapply(observed$hmo_n, quad, median, na.rm = TRUE)[levels(quad)]),
    draw_med = apply(quad_mat, 2, median, na.rm = TRUE),
    draw_lo = apply(quad_mat, 2, quantile, 0.025, na.rm = TRUE),
    draw_hi = apply(quad_mat, 2, quantile, 0.975, na.rm = TRUE),
    row.names = NULL)
  
  gradient_holds = mean(apply(quad_mat, 1, function(r) !is.unsorted(r, na.rm = TRUE)), na.rm = TRUE)
  
  but_draw = t(sapply(draws, function(d) {
    tb = but_table(d$but_cells)
    c(term_capable = tb["capable", "Term"],
      preterm_capable = tb["capable", "Preterm"],
      p = fisher.test(tb)$p.value)
  }))
  
  cat("\n================ scope: ", scope, " ================\n", sep = '')
  cat("\nHMO repertoire by quadrant\n")
  print(hmo_summary, row.names = FALSE)
  cat("\nthe gradient is monotonic in ", round(100 * gradient_holds, 1),
      " percent of the ", n_draws, " permutations\n", sep = '')
  
  cat("\nbutyrate capability across ", n_draws, " permutations\n", sep = '')
  cat("  Term subjects with capability:    median ", median(but_draw[, "term_capable"]),
      ", range ", min(but_draw[, "term_capable"]), " to ", max(but_draw[, "term_capable"]),
      " (observed ", but_obs_tab["capable", "Term"], ")\n", sep = '')
  cat("  Preterm subjects with capability: median ", median(but_draw[, "preterm_capable"]),
      ", range ", min(but_draw[, "preterm_capable"]), " to ", max(but_draw[, "preterm_capable"]),
      " (observed ", but_obs_tab["capable", "Preterm"], ")\n", sep = '')
  cat("  Fisher p: median ", signif(median(but_draw[, "p"]), 3),
      ", 95 percent interval ", signif(quantile(but_draw[, "p"], 0.025), 3), " to ",
      signif(quantile(but_draw[, "p"], 0.975), 3), "\n", sep = '')
  cat("  permutations reaching p < 0.05: ", round(100 * mean(but_draw[, "p"] < 0.05), 1),
      " percent\n", sep = '')
  
  results[[scope]] = list(hmo_summary = hmo_summary, gradient_holds = gradient_holds,
                          quad_draws = quad_mat, but_draws = but_draw)
}

saveRDS(list(pool_report = pool_report, observed_but = but_obs_tab, observed_but_p = but_obs_p,
             observed_hmo = observed$hmo_n, scopes = results),
        "sensitivity/strain_assignment.rds")

write.table(pool_report, file = "sensitivity/strain_assignment_pool.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nWritten sensitivity/strain_assignment.rds and sensitivity/strain_assignment_pool.txt\n")