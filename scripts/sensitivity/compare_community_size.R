# ==================================================================================================================
# Does the community size of the simulation drive the reported fermentation results?
#
# The published simulations seed each arena with approximately five hundred individuals drawn from the measured
# relative abundances. A reviewer asked for the same simulations at five thousand. The arena holds ten thousand grid
# positions in both cases, so the terminal biomass is the same under both settings and the single difference is the
# number of doublings the community needs in order to fill the arena, twenty fold against two.
#
# Two questions are separated here, because they have different answers.
#
#   1. Does scaling admit organisms that were absent before? The construction of the inoculum makes this impossible:
#      the count of each sequence variant is round(relative abundance x total), and any variant whose count rounds to
#      zero while its relative abundance is non-zero is raised to one. Every detected variant therefore receives at
#      least one individual at five hundred, and scaling cannot add a new one. This is verified on the simulated
#      output rather than assumed, by comparing the set of species that appear in the growth table.
#
#   2. Does the fermentation output change? It can, and for a reason unrelated to the first question. Twenty fold
#      expansion gives the faster growing members room to displace the slower ones, while two fold expansion does
#      not, so the terminal composition under the larger inoculum stays closer to the measured composition.
#
# The product that matters for the reviewer's concern is butyrate, so the crossing of the detection floor is counted
# per subject rather than summarised only as a median fold change: a product that is absent in most subjects is not
# described by its median.
#
#   Needs: extracted_no_treat_{breast,formula} and extracted_no_treat_{breast,formula}_n5000
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

detect_floor <- 1e-6

# plotSubCurve(useNames = TRUE) returns twelve names for seven substances, so the names are folded first
name_map <- c("acetate" = "Acetate", "Acetate" = "Acetate",
              "but" = "Butyrate", "butyrate" = "Butyrate", "Butyrate" = "Butyrate",
              "propionate" = "Propionate", "Propionate" = "Propionate",
              "formate" = "Formate", "Formate" = "Formate",
              "succinate" = "Succinate", "Succinate" = "Succinate",
              "(R)-lactate" = "D-lactate", "D-lactate" = "D-lactate",
              "(S)-lactate" = "L-lactate", "L-lactate" = "L-lactate")

# Carbon atoms per molecule. A sum over molar concentrations is not a carbon balance, so the totals below are
# weighted by this.
carbon_n <- c(Acetate = 2, Propionate = 3, Butyrate = 4, Formate = 1,
              Succinate = 4, "D-lactate" = 3, "L-lactate" = 3)

products <- names(carbon_n)

# ---- Subjects and their clinical group ---------------------------------------------------------------------------
ids <- readLines("id_list.txt")
ids <- ids[nzchar(ids)]

meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")

# The column holding the clinical group is found by its contents rather than by a guessed name
group_col <- NA_character_
for (cn in colnames(meta)) {
  v <- as.character(meta[[cn]])
  if (any(grepl("preterm", v, ignore.case = TRUE))) { group_col <- cn; break }
}
if (is.na(group_col)) stop("No column of metadata.tsv contains a clinical group label")
cat("Clinical group taken from column", group_col, "\n")

group_of <- function(id) {
  g <- unique(as.character(meta[[group_col]][meta$ID == id]))
  if (length(g) == 1) g else NA_character_
}
grp <- vapply(ids, group_of, character(1))
cat("Subjects per group:\n")
print(table(grp, useNA = "ifany"))

# ---- Loader ------------------------------------------------------------------------------------------------------
read_one <- function(diet, size, id) {
  dir <- if (size == 500) paste0("extracted_no_treat_", diet) else paste0("extracted_no_treat_", diet, "_n5000")
  f <- file.path(dir, paste0(id, ".rds"))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}

scfa_vec <- function(obj) {
  s <- obj$scfa_end
  nm <- name_map[as.character(s$sub)]
  if (any(is.na(nm))) stop("Unmapped substance name: ", paste(unique(s$sub[is.na(nm)]), collapse = ", "))
  v <- tapply(s$value, nm, sum)
  out <- setNames(rep(0, length(products)), products)
  out[names(v)] <- v
  out
}

total_cells <- function(obj) {
  g <- obj$growth
  s <- tapply(g$value, g$time, sum)
  c(first = as.numeric(s[1]), last = as.numeric(s[length(s)]), peak = max(s))
}

species_set <- function(obj) sort(unique(as.character(obj$growth$species)))

# ---- Assemble ----------------------------------------------------------------------------------------------------
rows <- NULL
spec_rows <- NULL
for (diet in c("breast", "formula")) {
  for (id in ids) {
    a <- read_one(diet, 500, id)
    b <- read_one(diet, 5000, id)
    if (is.null(a) || is.null(b)) { cat("Missing a pair for", diet, id, "\n"); next }
    
    va <- scfa_vec(a)
    vb <- scfa_vec(b)
    ca <- total_cells(a)
    cb <- total_cells(b)
    sa <- species_set(a)
    sb <- species_set(b)
    
    spec_rows <- rbind(spec_rows, data.frame(
      ID = id, diet = diet, group = grp[[id]],
      n_species_500 = length(sa), n_species_5000 = length(sb),
      identical_set = identical(sa, sb),
      only_5000 = paste(setdiff(sb, sa), collapse = ";"),
      only_500 = paste(setdiff(sa, sb), collapse = ";"),
      cells_first_500 = ca[["first"]], cells_last_500 = ca[["last"]],
      cells_first_5000 = cb[["first"]], cells_last_5000 = cb[["last"]],
      stringsAsFactors = FALSE))
    
    for (p in products) {
      rows <- rbind(rows, data.frame(
        ID = id, diet = diet, group = grp[[id]], product = p,
        v500 = as.numeric(va[[p]]), v5000 = as.numeric(vb[[p]]),
        stringsAsFactors = FALSE))
    }
  }
}

rows$detect_500 <- rows$v500 > detect_floor
rows$detect_5000 <- rows$v5000 > detect_floor
rows$fold <- ifelse(rows$v500 > detect_floor, rows$v5000 / rows$v500, NA)

# ==================================================================================================================
# 1. Species set
# ==================================================================================================================
cat("\n==================== species set, 500 against 5000 ====================\n")
cat("subject by medium pairs compared:", nrow(spec_rows), "\n")
cat("pairs whose species set is identical:", sum(spec_rows$identical_set), "\n")
if (any(!spec_rows$identical_set)) {
  cat("\npairs that differ:\n")
  print(spec_rows[!spec_rows$identical_set,
                  c("ID", "diet", "n_species_500", "n_species_5000", "only_5000", "only_500")],
        row.names = FALSE)
} else {
  cat("No pair differs, so scaling the inoculum admits no organism that was absent before.\n")
}
cat("\nspecies per community, median:", median(spec_rows$n_species_500),
    "at 500 and", median(spec_rows$n_species_5000), "at 5000\n")

# ==================================================================================================================
# 2. Terminal biomass
# ==================================================================================================================
cat("\n==================== terminal biomass ====================\n")
cat("500   seeded median", median(spec_rows$cells_first_500),
    "  terminal median", median(spec_rows$cells_last_500),
    "  at the arena cap:", sum(spec_rows$cells_last_500 >= 9999), "of", nrow(spec_rows), "\n")
cat("5000  seeded median", median(spec_rows$cells_first_5000),
    "  terminal median", median(spec_rows$cells_last_5000),
    "  at the arena cap:", sum(spec_rows$cells_last_5000 >= 9999), "of", nrow(spec_rows), "\n")

# ==================================================================================================================
# 3. Per product change, paired within subject and medium
# ==================================================================================================================
cat("\n==================== fermentation products ====================\n")
res <- NULL
for (diet in c("breast", "formula")) {
  for (p in products) {
    d <- rows[rows$diet == diet & rows$product == p, ]
    w <- suppressWarnings(wilcox.test(d$v5000, d$v500, paired = TRUE))
    res <- rbind(res, data.frame(
      diet = diet, product = p, n = nrow(d),
      median_500 = median(d$v500), median_5000 = median(d$v5000),
      median_fold = if (all(is.na(d$fold))) NA else median(d$fold, na.rm = TRUE),
      n_detect_500 = sum(d$detect_500), n_detect_5000 = sum(d$detect_5000),
      n_gained = sum(!d$detect_500 & d$detect_5000),
      n_lost = sum(d$detect_500 & !d$detect_5000),
      p_raw = w$p.value, stringsAsFactors = FALSE))
  }
}
res$p_adj <- p.adjust(res$p_raw, method = "BH")

for (diet in c("breast", "formula")) {
  cat("\n---- ", diet, " ----\n", sep = "")
  r <- res[res$diet == diet, ]
  r <- r[order(-r$median_5000), ]
  print(data.frame(product = r$product,
                   med_500 = signif(r$median_500, 4),
                   med_5000 = signif(r$median_5000, 4),
                   fold = round(r$median_fold, 3),
                   det_500 = paste0(r$n_detect_500, "/", r$n),
                   det_5000 = paste0(r$n_detect_5000, "/", r$n),
                   gained = r$n_gained, lost = r$n_lost,
                   p_adj = signif(r$p_adj, 3)),
        row.names = FALSE)
}

# ==================================================================================================================
# 4. Butyrate in detail, since its median is zero at 500
# ==================================================================================================================
cat("\n==================== butyrate ====================\n")
for (diet in c("breast", "formula")) {
  d <- rows[rows$diet == diet & rows$product == "Butyrate", ]
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("detectable at 500:", sum(d$detect_500), "of", nrow(d), "\n")
  cat("detectable at 5000:", sum(d$detect_5000), "of", nrow(d), "\n")
  cat("gained detection:", sum(!d$detect_500 & d$detect_5000),
      "   lost detection:", sum(d$detect_500 & !d$detect_5000), "\n")
  cat("\nby clinical group, number detectable:\n")
  tab <- table(d$group, factor(ifelse(d$detect_500, "det_500", "zero_500")))
  print(tab)
  tab2 <- table(d$group, factor(ifelse(d$detect_5000, "det_5000", "zero_5000")))
  print(tab2)
  if (nrow(tab2) >= 2 && ncol(tab2) == 2) {
    cat("\nFisher test on detection at 5000 across groups:\n")
    print(fisher.test(tab2))
  }
  cat("\nsubjects that gained detection:\n")
  g <- d[!d$detect_500 & d$detect_5000, c("ID", "group", "v500", "v5000")]
  if (nrow(g)) print(g[order(-g$v5000), ], row.names = FALSE) else cat("  none\n")
}

# ==================================================================================================================
# 5. Carbon weighted total
# ==================================================================================================================
cat("\n==================== carbon weighted total output ====================\n")
carb <- NULL
for (diet in c("breast", "formula")) {
  for (id in ids) {
    d <- rows[rows$diet == diet & rows$ID == id, ]
    if (nrow(d) == 0) next
    c500 <- sum(d$v500 * carbon_n[d$product])
    c5000 <- sum(d$v5000 * carbon_n[d$product])
    carb <- rbind(carb, data.frame(ID = id, diet = diet, group = d$group[1],
                                   c500 = c500, c5000 = c5000,
                                   c_fold = c5000 / c500, stringsAsFactors = FALSE))
  }
}
for (diet in c("breast", "formula")) {
  d <- carb[carb$diet == diet, ]
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("carbon weighted total, median", signif(median(d$c500), 4), "at 500 and",
      signif(median(d$c5000), 4), "at 5000, median fold", round(median(d$c_fold), 3), "\n")
  cat("subjects whose total falls:", sum(d$c_fold < 1), "of", nrow(d), "\n")
  print(wilcox.test(d$c5000, d$c500, paired = TRUE))
  cat("by group, median fold:\n")
  print(round(tapply(d$c_fold, d$group, median), 3))
}

# ==================================================================================================================
# Output
# ==================================================================================================================
write.table(rows, file = "community_size_by_product.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(res, file = "community_size_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(spec_rows, file = "community_size_species.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(carb, file = "community_size_carbon.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten community_size_by_product.txt, community_size_summary.txt,",
    "community_size_species.txt and community_size_carbon.txt\n")