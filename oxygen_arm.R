# ==================================================================================================================
# Does the model express the redox account of Enterobacteriaceae dominance once oxygen is varied?
#
# Oxygen reaches the colon by diffusion from the epithelium rather than through the lumen with the diet, so the host
# absorption rule, which models uptake in the small intestine, does not apply to it. In the published simulations
# oxygen was present in both media at 0.01 mM and was reduced to 0.0005 mM by that rule, which leaves the arena
# effectively anoxic. Two further levels were therefore simulated with oxygen exempt from the rule, at 0.01 mM and
# at 0.1 mM, so that the published baseline serves as the anoxic end of a three point gradient.
#
# Precise luminal oxygen concentrations for the preterm colon are not available. The modelling study this work
# cites for the facultative to obligate anaerobe succession states that its own oxygen levels were chosen to span a
# range in the absence of such data, and the levels here are chosen on the same basis. The lower of the two is
# below the measured upper bound for the most luminal aspect of the healthy colon, which is a pO2 under 10 mmHg,
# about 0.013 mM at 37 degrees. The higher is an order of magnitude above that and is labelled as such.
#
# The concentration in the arena is uniform, while oxygen in the intestine falls steeply from the epithelial
# surface to the lumen over about a hundred micrometres, so each level represents one point of that gradient rather
# than the gradient itself.
#
#   Needs: extracted_no_treat_{diet}, extracted_no_treat_{diet}_o2_0.01, extracted_no_treat_{diet}_o2_0.1
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

detect_floor <- 1e-6

name_map <- c("acetate" = "Acetate", "Acetate" = "Acetate",
              "but" = "Butyrate", "butyrate" = "Butyrate", "Butyrate" = "Butyrate",
              "propionate" = "Propionate", "Propionate" = "Propionate",
              "formate" = "Formate", "Formate" = "Formate",
              "succinate" = "Succinate", "Succinate" = "Succinate",
              "(R)-lactate" = "D-lactate", "D-lactate" = "D-lactate",
              "(S)-lactate" = "L-lactate", "L-lactate" = "L-lactate")

carbon_n <- c(Acetate = 2, Propionate = 3, Butyrate = 4, Formate = 1,
              Succinate = 4, "D-lactate" = 3, "L-lactate" = 3)
products <- names(carbon_n)

# Classified by the genus in the reconstruction name. Every reconstruction in this library carries an oxygen
# exchange reaction, so a classification by that reaction would put every organism in one class and is not usable.
entero_pat <- paste("Escherichia", "Enterobacter", "Klebsiella", "Citrobacter", "Salmonella",
                    "Serratia", "Proteus", "Cronobacter", "Shigella", "Raoultella", sep = "|")
bifido_pat <- "Bifidobacterium"
clostr_pat <- paste("Clostridium", "Clostridioides", "Roseburia", "Eubacterium", "Faecalibacterium",
                    "Blautia", "Ruminococcus", "Anaerostipes", "Subdoligranulum", "Coprococcus", sep = "|")

levels_o2 <- c(anoxic = "", mid = "_o2_0.01", high = "_o2_0.1")

ids <- readLines("id_list.txt")
ids <- ids[nzchar(ids)]
meta <- read.table("metadata.tsv", header = TRUE, row.names = 1, sep = "\t")
grp <- setNames(as.character(meta$group), as.character(meta$ID))

# ---- Loader ------------------------------------------------------------------------------------------------------
read_one <- function(diet, lv, id) {
  f <- file.path(paste0("extracted_no_treat_", diet, levels_o2[[lv]]), paste0(id, ".rds"))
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

composition <- function(obj) {
  g <- obj$growth
  g <- g[g$time == max(g$time), ]
  tot <- sum(g$value)
  sp <- as.character(g$species)
  c(total = tot,
    entero = sum(g$value[grepl(entero_pat, sp)]) / tot,
    bifido = sum(g$value[grepl(bifido_pat, sp)]) / tot,
    clostr = sum(g$value[grepl(clostr_pat, sp)]) / tot,
    n_species = length(unique(sp[g$value > 0])))
}

# ---- Assemble ----------------------------------------------------------------------------------------------------
comp <- NULL
prod <- NULL
for (diet in c("breast", "formula")) {
  for (id in ids) {
    ok <- TRUE
    for (lv in names(levels_o2)) if (is.null(read_one(diet, lv, id))) ok <- FALSE
    if (!ok) { cat("incomplete oxygen series for", diet, id, "\n"); next }
    for (lv in names(levels_o2)) {
      o <- read_one(diet, lv, id)
      cp <- composition(o)
      comp <- rbind(comp, data.frame(ID = id, diet = diet, group = grp[[id]], level = lv,
                                     total = cp[["total"]], entero = cp[["entero"]],
                                     bifido = cp[["bifido"]], clostr = cp[["clostr"]],
                                     n_species = cp[["n_species"]], stringsAsFactors = FALSE))
      v <- scfa_vec(o)
      for (p in products) {
        prod <- rbind(prod, data.frame(ID = id, diet = diet, group = grp[[id]], level = lv,
                                       product = p, value = as.numeric(v[[p]]), stringsAsFactors = FALSE))
      }
    }
  }
}
comp$level <- factor(comp$level, levels = names(levels_o2))
prod$level <- factor(prod$level, levels = names(levels_o2))
cat("\ncomplete oxygen series:", length(unique(paste(comp$ID, comp$diet))), "of", 2 * length(ids), "\n")

# ==================================================================================================================
# 1. Community composition against oxygen
# ==================================================================================================================
cat("\n==================== community composition ====================\n")
for (diet in c("breast", "formula")) {
  d <- comp[comp$diet == diet, ]
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("  terminal biomass, median by level:  ")
  print(round(tapply(d$total, d$level, median)))
  cat("  Enterobacteriaceae share, median:   ")
  print(round(tapply(d$entero, d$level, median), 4))
  cat("  Bifidobacterium share, median:      ")
  print(round(tapply(d$bifido, d$level, median), 4))
  cat("  Clostridia and relatives, median:   ")
  print(round(tapply(d$clostr, d$level, median), 4))
  cat("  species per community, median:      ")
  print(tapply(d$n_species, d$level, median))
  
  for (lv in c("mid", "high")) {
    a <- d$entero[d$level == "anoxic"]
    b <- d$entero[d$level == lv]
    w <- suppressWarnings(wilcox.test(b, a, paired = TRUE))
    cat(sprintf("\n  Enterobacteriaceae share, anoxic against %-5s median change %+.4f   paired p = %.4g\n",
                lv, median(b - a), w$p.value))
    cat(sprintf("     rises in %d of %d subjects\n", sum(b > a), length(a)))
  }
}

# ==================================================================================================================
# 2. Fermentation products against oxygen
# ==================================================================================================================
cat("\n==================== fermentation products ====================\n")
res <- NULL
for (diet in c("breast", "formula")) {
  for (p in products) {
    for (lv in c("mid", "high")) {
      a <- prod$value[prod$diet == diet & prod$product == p & prod$level == "anoxic"]
      b <- prod$value[prod$diet == diet & prod$product == p & prod$level == lv]
      if (length(a) != length(b) || length(a) < 6) next
      w <- suppressWarnings(wilcox.test(b, a, paired = TRUE))
      res <- rbind(res, data.frame(diet = diet, product = p, level = lv, n = length(a),
                                   med_anoxic = median(a), med_level = median(b),
                                   n_up = sum(b > a), n_down = sum(b < a),
                                   p_raw = w$p.value, stringsAsFactors = FALSE))
    }
  }
}
res$p_adj <- p.adjust(res$p_raw, method = "BH")
for (diet in c("breast", "formula")) {
  cat("\n---- ", diet, " ----\n", sep = "")
  r <- res[res$diet == diet, ]
  r <- r[order(r$p_adj), ]
  print(data.frame(product = r$product, level = r$level,
                   anoxic = signif(r$med_anoxic, 4), oxygenated = signif(r$med_level, 4),
                   up = r$n_up, down = r$n_down, p_adj = signif(r$p_adj, 3)),
        row.names = FALSE)
}

# ==================================================================================================================
# 3. Carbon weighted total
# ==================================================================================================================
cat("\n==================== carbon weighted total output ====================\n")
carb <- NULL
for (diet in c("breast", "formula")) {
  for (id in unique(prod$ID[prod$diet == diet])) {
    v <- sapply(names(levels_o2), function(lv) {
      d <- prod[prod$diet == diet & prod$ID == id & prod$level == lv, ]
      sum(d$value * carbon_n[d$product])
    })
    carb <- rbind(carb, data.frame(ID = id, diet = diet, group = grp[[id]],
                                   anoxic = v[["anoxic"]], mid = v[["mid"]], high = v[["high"]],
                                   stringsAsFactors = FALSE))
  }
}
for (diet in c("breast", "formula")) {
  d <- carb[carb$diet == diet, ]
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("  median carbon output   anoxic", signif(median(d$anoxic), 4),
      "  mid", signif(median(d$mid), 4), "  high", signif(median(d$high), 4), "\n")
  for (lv in c("mid", "high")) {
    w <- suppressWarnings(wilcox.test(d[[lv]], d$anoxic, paired = TRUE))
    cat(sprintf("  anoxic against %-5s median change %+.4f   paired p = %.4g   falls in %d of %d\n",
                lv, median(d[[lv]] - d$anoxic), w$p.value, sum(d[[lv]] < d$anoxic), nrow(d)))
  }
  cat("  by group, median change at the high level:\n")
  print(round(tapply(d$high - d$anoxic, d$group, median), 4))
}

# ==================================================================================================================
# 4. Is the oxygen response different between the clinical groups
# ==================================================================================================================
cat("\n==================== oxygen response by clinical group ====================\n")
for (diet in c("breast", "formula")) {
  d <- comp[comp$diet == diet, ]
  w <- reshape(d[, c("ID", "group", "level", "entero")], idvar = c("ID", "group"),
               timevar = "level", direction = "wide")
  w$delta <- w$entero.high - w$entero.anoxic
  cat("\n---- ", diet, " ----\n", sep = "")
  cat("  change in Enterobacteriaceae share from anoxic to high, median by group:\n")
  print(round(tapply(w$delta, w$group, median), 4))
  print(kruskal.test(delta ~ factor(group), data = w))
}

write.table(comp, file = "oxygen_composition.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(prod, file = "oxygen_products.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(res, file = "oxygen_products_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(carb, file = "oxygen_carbon.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nWritten oxygen_composition.txt, oxygen_products.txt, oxygen_products_summary.txt and oxygen_carbon.txt\n")