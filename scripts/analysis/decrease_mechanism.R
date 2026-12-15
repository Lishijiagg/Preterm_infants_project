# ==================================================================================================================
# Why the carbon weighted fermentation output falls in some subjects at the lowest supplement target.
#
# The hypothesis is competition: at a low supplement level the added substrates are taken up by members that do not
# secrete the measured fermentation products, which diverts them from the members that do. If that is what happens,
# the abundance of the non-secreting members should rise relative to the secreting ones in exactly the subjects
# whose carbon output falls, and not in the others.
#
# Secretion is read from the flux table of the control simulation of the same subject and medium, so a member is
# classified by what it does in that subject rather than by its taxonomy.
#
#   Needs: dose_response_by_subject.txt, written by dose_response.R
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

scfa_reactions <- c("EX_ac(e)", "EX_ppa(e)", "EX_succ(e)", "EX_lac_D(e)",
                    "EX_lac_L(e)", "EX_for(e)", "EX_but(e)")

# ---- Loader ------------------------------------------------------------------------------------------------------
# growth holds one row per species and time step, flux one row per species, reaction and time step
read_one <- function(cond, id) {
  f <- file.path(paste0("extracted_", cond), paste0(id, ".rds"))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}

final_abundance <- function(obj) {
  g <- obj$growth
  if (is.null(g) || nrow(g) == 0) return(NULL)
  g <- g[g$time == max(g$time), ]
  res <- aggregate(value ~ species, data = g, FUN = sum)
  names(res) <- c("species", "abundance")
  res
}

secretors <- function(obj) {
  fl <- obj$flux
  if (is.null(fl) || nrow(fl) == 0) return(character(0))
  fl <- fl[fl$rea %in% scfa_reactions & fl$mflux > 0, ]
  unique(as.character(fl$spec))
}

# ---- Assemble ----------------------------------------------------------------------------------------------------
w <- read.table("dose_response_by_subject.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ids <- sort(unique(w$ID))

rows <- NULL
for (diet in c("breast", "formula")) {
  for (id in ids) {
    ctrl <- read_one(paste0("no_treat_", diet), id)
    low <- read_one(paste0("supp_", diet, "_d1"), id)
    if (is.null(ctrl) || is.null(low)) next

    a0 <- final_abundance(ctrl)
    a1 <- final_abundance(low)
    if (is.null(a0) || is.null(a1)) next

    sec <- secretors(ctrl)
    # The two tables must use the same species labels, or the classification silently matches nothing
    if (length(sec) > 0 && !any(sec %in% a0$species)) {
      stop("Species labels differ between the flux and the growth table for ", id, " ", diet)
    }

    ab <- merge(a0, a1, by = "species", all = TRUE, suffixes = c("_d0", "_d1"))
    ab$abundance_d0[is.na(ab$abundance_d0)] <- 0
    ab$abundance_d1[is.na(ab$abundance_d1)] <- 0
    ab$secretor <- ab$species %in% sec

    tot0 <- sum(ab$abundance_d0)
    tot1 <- sum(ab$abundance_d1)
    sec0 <- sum(ab$abundance_d0[ab$secretor])
    sec1 <- sum(ab$abundance_d1[ab$secretor])

    rows <- rbind(rows, data.frame(
      ID = id, diet = diet,
      n_species = nrow(ab), n_secretor = sum(ab$secretor),
      total_d0 = tot0, total_d1 = tot1,
      secretor_d0 = sec0, secretor_d1 = sec1,
      secretor_share_d0 = sec0 / tot0, secretor_share_d1 = sec1 / tot1,
      stringsAsFactors = FALSE))
  }
}

rows$share_change <- rows$secretor_share_d1 - rows$secretor_share_d0
rows$total_change <- rows$total_d1 / rows$total_d0

# ---- Compare the subjects whose carbon output falls with the rest -------------------------------------------------
w_small <- w[, c("ID", "diet", "group", "c_fold_1")]
rows <- merge(rows, w_small, by = c("ID", "diet"), all.x = TRUE)
rows$down <- rows$c_fold_1 < 1

for (diet in c("breast", "formula")) {
  r <- rows[rows$diet == diet, ]
  cat("\n==================== ", diet, " ====================\n", sep = "")
  cat("subjects whose carbon output falls: ", sum(r$down), " of ", nrow(r), "\n\n", sep = "")

  cat("share of the community made up of secretors, change from control to 1 mM\n")
  cat("  falls:      median ", round(median(r$share_change[r$down]), 4),
      "  (", round(min(r$share_change[r$down]), 4), " to ",
      round(max(r$share_change[r$down]), 4), ")\n", sep = "")
  cat("  rises:      median ", round(median(r$share_change[!r$down]), 4),
      "  (", round(min(r$share_change[!r$down]), 4), " to ",
      round(max(r$share_change[!r$down]), 4), ")\n", sep = "")
  if (sum(r$down) >= 2 && sum(!r$down) >= 2) {
    print(wilcox.test(r$share_change[r$down], r$share_change[!r$down]))
  }

  cat("\ntotal community size at 1 mM relative to the control\n")
  cat("  falls:      median ", round(median(r$total_change[r$down]), 4), "\n", sep = "")
  cat("  rises:      median ", round(median(r$total_change[!r$down]), 4), "\n", sep = "")

  cat("\nper subject, the subjects whose carbon output falls\n")
  d <- r[r$down, c("ID", "group", "c_fold_1", "secretor_share_d0", "secretor_share_d1",
                   "share_change", "total_change")]
  print(d[order(d$c_fold_1), ], row.names = FALSE)
}

# ---- The members that gain the most in those subjects ------------------------------------------------------------
cat("\n==================== members gaining the most where the output falls ====================\n")
gain_rows <- NULL
for (i in which(rows$down)) {
  id <- rows$ID[i]
  diet <- rows$diet[i]
  ctrl <- read_one(paste0("no_treat_", diet), id)
  low <- read_one(paste0("supp_", diet, "_d1"), id)
  a0 <- final_abundance(ctrl)
  a1 <- final_abundance(low)
  sec <- secretors(ctrl)
  ab <- merge(a0, a1, by = "species", all = TRUE, suffixes = c("_d0", "_d1"))
  ab$abundance_d0[is.na(ab$abundance_d0)] <- 0
  ab$abundance_d1[is.na(ab$abundance_d1)] <- 0
  ab$delta <- ab$abundance_d1 - ab$abundance_d0
  ab$secretor <- ab$species %in% sec
  ab <- ab[order(-ab$delta), ]
  top <- head(ab, 3)
  top$ID <- id
  top$diet <- diet
  gain_rows <- rbind(gain_rows, top)
}
print(gain_rows[, c("ID", "diet", "species", "secretor", "abundance_d0", "abundance_d1", "delta")],
      row.names = FALSE)

cat("\nof the three largest gainers in each of these subjects, how many secrete a measured product:\n")
print(table(gain_rows$secretor))

write.table(rows, file = "decrease_mechanism_by_subject.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(gain_rows, file = "decrease_mechanism_top_gainers.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten decrease_mechanism_by_subject.txt and decrease_mechanism_top_gainers.txt\n")
