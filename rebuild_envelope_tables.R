# ==================================================================================================================
# Rebuild the two flux envelope supplementary tables from the stored results
#
# The files Supplementary_Table_S22.txt and Supplementary_Table_S22b.txt cannot be used. Two faults:
#
#   1. Several complete records were written into a single Compound cell, so the Compound field of some rows holds
#      tab and newline characters and the file no longer parses as a table.
#   2. S22b reports an mtf flux and classifies permutations against it. The simulations solve a plain flux balance
#      problem with no secondary objective, so that comparison is not the one the simulations perform. The
#      replacement is built from the FBA permutations in sensitivity/fba_uniqueness.rds.
#
# Nothing is recomputed. Both tables are written again from the stored rds objects, which are intact, with the
# compound labels brought into line with the manuscript, which writes the fucosyllactoses as 2'-FL and 3'-FL.
#
# Before writing, every field is checked for a tab or a newline, which is the specific fault of the old files.
#
#   Needs: sensitivity/flux_envelope_probiotics.rds, sensitivity/flux_envelope_residents.rds,
#          sensitivity/fba_uniqueness.rds
#   Writes: Table_flux_envelope_strains.txt, Table_flux_envelope_residents.txt, Table_fba_uniqueness.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

# ---- Compound labels -------------------------------------------------------------------------------------------
# Keyed on the reaction identifier rather than on any existing label column, so the names in the tables and the
# names in the manuscript cannot drift apart.
label_map <- c(
  "EX_ac(e)" = "Acetate",
  "EX_for(e)" = "Formate",
  "EX_ppa(e)" = "Propionate",
  "EX_but(e)" = "Butyrate",
  "EX_succ(e)" = "Succinate",
  "EX_lac_D(e)" = "(R)-Lactate",
  "EX_lac_L(e)" = "(S)-Lactate",
  "EX_2fuclac(e)" = "2'-FL",
  "EX_3fuclac(e)" = "3'-FL",
  "EX_lacnttr(e)" = "LNT",
  "EX_lacnnttr(e)" = "LNnT",
  "EX_3slac(e)" = "3'-SL",
  "EX_6slac(e)" = "6'-SL",
  "EX_dfuclac(e)" = "DFL",
  "EX_lacdfucttr(e)" = "LDFT"
)

add_label <- function(d) {
  lab <- unname(label_map[as.character(d$reaction)])
  if (any(is.na(lab))) {
    cat("reactions with no label:\n")
    print(sort(unique(as.character(d$reaction)[is.na(lab)])))
    stop("Add the missing reactions to label_map before writing")
  }
  d$compound <- lab
  d
}

# A field holding a tab or a newline is what broke the old files, so nothing is written until this passes.
safe_write <- function(d, file) {
  chr <- sapply(d, is.character)
  bad <- sapply(d[, chr, drop = FALSE], function(x) any(grepl("[\t\r\n]", x)))
  if (any(bad)) {
    cat("columns holding a tab or a newline:", paste(names(bad)[bad], collapse = ", "), "\n")
    stop("A field holds a separator; the table would not parse")
  }
  write.table(d, file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("written", file, " rows:", nrow(d), " columns:", ncol(d), "\n")
}

# ---- Table 1: capability bounds of the candidate intervention strains ------------------------------------------
p <- as.data.frame(readRDS("sensitivity/flux_envelope_probiotics.rds"))
cat("probiotic envelope rows:", nrow(p), "  modes:", paste(unique(p$mode), collapse = ", "),
    "  media:", paste(sort(unique(p$medium)), collapse = ", "), "\n")

pc <- p[p$mode == "capability", ]
pc <- add_label(pc)
strain_tab <- data.frame(
  strain = pc$strain,
  medium = pc$medium,
  compound = pc$compound,
  reaction = pc$reaction,
  in_model = pc$present,
  min_flux = round(pc$min_flux, 4),
  max_flux = round(pc$max_flux, 4),
  stringsAsFactors = FALSE
)
strain_tab <- strain_tab[order(strain_tab$strain, strain_tab$medium, strain_tab$compound), ]
cat("\nexpected rows, 7 strains x", length(unique(pc$medium)), "media x 15 reactions:",
    7 * length(unique(pc$medium)) * 15, "  actual:", nrow(strain_tab), "\n")
safe_write(strain_tab, "Table_flux_envelope_strains.txt")

# ---- Table 2: capability bounds of the resident reconstructions ------------------------------------------------
r <- as.data.frame(readRDS("sensitivity/flux_envelope_residents.rds"))
rc <- r[r$mode == "capability", ]
rc <- add_label(rc)
res_tab <- data.frame(
  model = rc$model,
  medium = rc$medium,
  compound = rc$compound,
  reaction = rc$reaction,
  in_model = rc$present,
  min_flux = round(rc$min_flux, 4),
  max_flux = round(rc$max_flux, 4),
  stringsAsFactors = FALSE
)
res_tab <- res_tab[order(res_tab$model, res_tab$medium, res_tab$compound), ]
safe_write(res_tab, "Table_flux_envelope_residents.txt")

# ---- Table 3: uniqueness of the exchange fluxes under plain FBA ------------------------------------------------
# One row per model, medium and reaction, summarising the six permutations of the reaction order. A flux smaller in
# absolute value than the solver feasibility tolerance is treated as zero before anything is compared.
u <- as.data.frame(readRDS("sensitivity/fba_uniqueness.rds"))
cat("\nuniqueness rows:", nrow(u), "  sets:", paste(unique(u$set), collapse = ", "),
    "  permutations:", length(unique(u$perm_id)), "\n")

tol <- 1e-6
u$flux_z <- ifelse(is.finite(u$flux) & abs(u$flux) < tol, 0, u$flux)
key <- paste(u$set, u$model, u$medium, u$reaction, sep = "\r")

agg <- function(f) tapply(u$flux_z, key, f)
n_fin <- agg(function(x) sum(is.finite(x)))
mn <- agg(function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_)
mx <- agg(function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_)
any_pos <- agg(function(x) any(is.finite(x) & x > 0))
any_neg <- agg(function(x) any(is.finite(x) & x < 0))

parts <- do.call(rbind, strsplit(names(mn), "\r", fixed = TRUE))
denom <- pmax(abs(mn), abs(mx))
uni <- data.frame(
  set = parts[, 1],
  model = parts[, 2],
  medium = parts[, 3],
  reaction = parts[, 4],
  permutations_solved = as.integer(n_fin),
  min_flux = round(as.numeric(mn), 6),
  max_flux = round(as.numeric(mx), 6),
  relative_spread = ifelse(denom > 0, round((mx - mn) / denom, 6), 0),
  stringsAsFactors = FALSE
)
uni <- add_label(uni)

# Readable strain name alongside the model identifier. The name is constant within a model, so the first value
# carries it.
strain_lookup <- tapply(as.character(u$strain), as.character(u$model), function(x) x[1])
uni$strain <- unname(strain_lookup[uni$model])

# The media grant every exchange reaction a trace uptake allowance of 0.01 mmol per gram dry weight per hour, so a
# lower bound sitting at that value is the allowance itself and not a direction the solver selected. Counting it as
# a reversal would record the spread in magnitude as a spread in direction. A reversal is therefore recorded only
# where the uptake exceeds the allowance.
trace_bound <- 0.01
uni$min_at_trace_bound <- is.finite(uni$min_flux) & uni$min_flux < 0 &
  uni$min_flux >= -(trace_bound + tol)
uni$classification <- ifelse(uni$permutations_solved < 2, "not assessable",
                             ifelse(any_neg & any_pos & !uni$min_at_trace_bound, "sign varies",
                                    ifelse((uni$max_flux - uni$min_flux) <= tol, "determined", "varies in magnitude")))
cat("rows whose lower bound sits at the trace uptake allowance:", sum(uni$min_at_trace_bound), "\n")
cat("reversals beyond the allowance:", sum(uni$classification == "sign varies"), "  by compound:\n")
print(table(uni$compound[uni$classification == "sign varies"]))

uni <- uni[, c("set", "model", "strain", "medium", "compound", "reaction", "permutations_solved",
               "min_flux", "max_flux", "relative_spread", "min_at_trace_bound", "classification")]
uni <- uni[order(uni$set, uni$model, uni$medium, uni$compound), ]
safe_write(uni, "Table_fba_uniqueness.txt")

# ---- The percentages the Methods quotes ------------------------------------------------------------------------
cat("\nclassification by set and medium, percent of the reactions solved in every permutation:\n")
ok <- uni[uni$permutations_solved >= 2, ]
for (s in sort(unique(ok$set))) {
  for (m in sort(unique(ok$medium[ok$set == s]))) {
    v <- ok$classification[ok$set == s & ok$medium == m]
    cat(sprintf("%-10s %-14s n=%-5d determined %5.1f%%  sign varies %5.1f%%  varies in magnitude %5.1f%%\n",
                s, m, length(v),
                100 * mean(v == "determined"), 100 * mean(v == "sign varies"),
                100 * mean(v == "varies in magnitude")))
  }
}
cat("\nThe figures quoted in the submitted Methods, 16.0% and 3.7% determined for the residents and 16.7% and\n")
cat("2.1% for the strains with 38.0% to 64.6% changing sign, came from the comparison against the minimum total\n")
cat("flux solution and do not reproduce here. The lines above replace them.\n")