# ==================================================================================================================
# Build the candidate intervention strain table, which becomes Table S8 at the final renumbering
#
# Reviewer A asked for a table with the name as used here, the current nomenclature, the status of the strain, the
# clinically evaluated strain it stands in for, and the AGORA2 or HMO-extended model identifier for each. The main
# text now states the principle and leaves the per-strain provenance to this table, so the table also carries the
# safety and supersession notes that were removed from the Methods.
#
# Two kinds of column. The literature columns are typed in below and cannot be derived from the data. The data
# columns are read from sensitivity/flux_envelope_probiotics.rds, which is the same object the flux envelope tables
# are built from, so the table cannot disagree with them. The script refuses to write unless all seven strains
# match between the two sources.
#
#   Needs: sensitivity/flux_envelope_probiotics.rds
#   Writes: Table_candidate_strains.txt
#   Run line by line.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
setwd("~/personal/sli/New_BacArena_project/")

# ---- Literature columns ----------------------------------------------------------------------------------------
# Keyed on the short name that the main text and the envelope tables both use. Nomenclature for the three
# lactobacilli follows Zheng et al. 2020; the bifidobacteria and C. butyricum are unchanged, and previous_name is
# left empty for those.
lit <- data.frame(
  strain = c("L.rhamnosus", "B.lactis", "B.bifidum", "B.infantis", "L.reuteri", "L.fermentum", "C.butyricum"),
  name_in_text = c("L. rhamnosus", "B. lactis", "B. bifidum", "B. infantis",
                   "L. reuteri", "L. fermentum", "C. butyricum"),
  current_name = c(
    "Lacticaseibacillus rhamnosus GG ATCC 53103",
    "Bifidobacterium animalis subsp. lactis BB-12",
    "Bifidobacterium bifidum BGN4",
    "Bifidobacterium longum subsp. infantis ATCC 15697",
    "Limosilactobacillus reuteri SD2112",
    "Limosilactobacillus fermentum IFO 3956",
    "Clostridium butyricum DSM 10702"),
  # An empty cell would read as missing data once the table is pasted into a spreadsheet, so the four names that
  # Zheng et al. 2020 did not revise say so.
  previous_name = c(
    "Lactobacillus rhamnosus GG",
    "Unchanged",
    "Unchanged",
    "Unchanged",
    "Lactobacillus reuteri SD2112",
    "Lactobacillus fermentum IFO 3956",
    "Unchanged"),
  # A culture collection column was dropped. Five of the seven numbers are already part of the strain name, two
  # could not be verified, and Reviewer A did not ask for the column. The one number that adds anything, the
  # ATCC accession of SD2112, is carried in the notes instead.
  status = c(
    "Commercial probiotic",
    "Commercial probiotic",
    "Commercial probiotic",
    "Taxonomic reference strain",
    "Withdrawn from clinical use",
    "Taxonomic reference strain",
    "Taxonomic reference strain"),
  clinically_evaluated_counterpart = c(
    "This strain",
    "This strain, recommended for preterm infants only as part of a three-strain combination",
    "This strain",
    "Bb-02, the component of the three-strain combination that this strain stands in for; the other commercialised strains of the subspecies are EVC001, M-63 and Bi-26",
    "DSM 17938",
    "CECT5716",
    "MIYAIRI 588 (CBM 588)"),
  phenotype_represented = c(
    "Lactate production",
    "Lactate production",
    "HMO catabolism",
    "HMO catabolism",
    "Lactate production",
    "Lactate production",
    "Butyrate production"),
  notes = c(
    "Included in the 2020 ESPGHAN conditional recommendations for preterm infants. An HMO-extended reconstruction of this strain exists in the library and carries the 3-FL exchange reaction; the reconstruction used here does not, and the basis for that choice is given in the Supplementary Methods",
    "Recommended in the 2020 ESPGHAN conditional recommendations as part of a combination with B. longum subsp. infantis Bb-02 and S. thermophilus TH-4, and not as a single strain. This reconstruction also serves as the resident reconstruction of ASV166, so in infants carrying that variant the arm adds individuals of a reconstruction already present rather than introducing new capacity",
    "Evaluated in human trials. This reconstruction also serves as the resident reconstruction of ASV034, so in infants carrying that variant the arm adds individuals of a reconstruction already present rather than introducing new capacity",
    "Type strain of the subspecies and a reference genome for HMO catabolism",
    "Deposited as ATCC 55730. Carries plasmid-encoded transferable tetracycline and lincomycin resistance and was superseded in clinical use by the plasmid-cured derivative DSM 17938. An HMO-extended reconstruction of this strain exists in the library and carries the 3-FL exchange reaction; the reconstruction used here does not, and the basis for that choice is given in the Supplementary Methods",
    "A sequenced strain of the species used here as a metabolic proxy. It is not the type strain of the species, which is ATCC 14931. An HMO-extended reconstruction of this strain exists in the library and carries the 3-FL exchange reaction; the reconstruction used here does not, and the basis for that choice is given in the Supplementary Methods",
    "Type strain of the species; the EFSA BIOHAZ panel has not granted QPS status to this species because botulinum neurotoxin type E genes occur in a minority of strains"),
  stringsAsFactors = FALSE
)

# ---- Data columns ----------------------------------------------------------------------------------------------
# Run this in the master script session. pro_names holds the model codes that the envelope also uses in its model
# column, and probiotics holds the file loaded for each in the same order, so the model file and the library it
# came from need no mapping typed in by hand.
if (!exists("pro_names") || !exists("probiotics")) {
  stop("Run this in the master script session, where pro_names and probiotics are defined")
}
if (length(pro_names) != length(probiotics)) {
  stop("pro_names and probiotics differ in length; the pairing by position would be wrong")
}
files <- data.frame(
  model_identifier = as.character(pro_names),
  model_file = basename(as.character(probiotics)),
  model_library = ifelse(grepl("AGORA2_with_HMO_degradation", as.character(probiotics)),
                         "HMO-extended", "AGORA2"),
  stringsAsFactors = FALSE
)
cat("model files by code:\n")
print(files)

p <- as.data.frame(readRDS("sensitivity/flux_envelope_probiotics.rds"))
pc <- p[p$mode == "capability" & p$medium == "Breast", ]
cat("strains in the envelope:", paste(sort(unique(pc$strain)), collapse = ", "), "\n")

hmo_rxn <- c("EX_2fuclac(e)", "EX_3fuclac(e)", "EX_lacnttr(e)", "EX_lacnnttr(e)",
             "EX_3slac(e)", "EX_6slac(e)", "EX_dfuclac(e)", "EX_lacdfucttr(e)")
prod_rxn <- c("EX_ac(e)" = "acetate", "EX_for(e)" = "formate", "EX_ppa(e)" = "propionate",
              "EX_but(e)" = "butyrate", "EX_succ(e)" = "succinate",
              "EX_lac_D(e)" = "(R)-lactate", "EX_lac_L(e)" = "(S)-lactate")

floor_flux <- 1e-6
strains <- sort(unique(as.character(pc$strain)))
derived <- data.frame(strain = strains, stringsAsFactors = FALSE)
derived$model_identifier <- NA_character_
derived$n_hmo_reactions <- NA_integer_
derived$products_exportable <- NA_character_

for (i in seq_along(strains)) {
  d <- pc[as.character(pc$strain) == strains[i], ]
  derived$model_identifier[i] <- unique(as.character(d$model))[1]
  derived$n_hmo_reactions[i] <- sum(d$reaction %in% hmo_rxn & d$present)
  ex <- d$reaction %in% names(prod_rxn) & d$present &
    is.finite(d$max_flux) & d$max_flux > floor_flux
  derived$products_exportable[i] <- paste(sort(unname(prod_rxn[as.character(d$reaction[ex])])),
                                          collapse = "; ")
}

# The library comes from the directory each file was loaded from. A model carrying any of the eight quantified HMO
# exchange reactions can only have come from the HMO-extended library, so that implication is checked here. The
# converse does not hold, because a reconstruction from that library need not carry any of the eight.
derived <- merge(derived, files, by = "model_identifier", all.x = TRUE)
if (any(is.na(derived$model_file))) {
  cat("codes in the envelope with no matching file:",
      paste(derived$model_identifier[is.na(derived$model_file)], collapse = ", "), "\n")
  stop("A model code in the envelope is not in pro_names; reconcile them before writing")
}
wrong <- derived$n_hmo_reactions > 0 & derived$model_library != "HMO-extended"
if (any(wrong)) {
  cat("strains carrying HMO reactions but loaded from outside the HMO-extended library:",
      paste(derived$strain[wrong], collapse = ", "), "\n")
  stop("A model carries HMO reactions that its library cannot supply; check the paths")
}

cat("\nderived columns:\n")
print(derived)

# ---- Merge and validate ----------------------------------------------------------------------------------------
missing_lit <- setdiff(derived$strain, lit$strain)
missing_dat <- setdiff(lit$strain, derived$strain)
if (length(missing_lit) > 0 || length(missing_dat) > 0) {
  cat("in the envelope but not typed in above:", paste(missing_lit, collapse = ", "), "\n")
  cat("typed in above but not in the envelope:", paste(missing_dat, collapse = ", "), "\n")
  stop("The two sources name different strains; reconcile them before writing")
}

tab <- merge(lit, derived, by = "strain", all = TRUE)
tab <- tab[match(lit$strain, tab$strain), ]
tab <- tab[, c("name_in_text", "current_name", "previous_name",
               "status", "clinically_evaluated_counterpart", "phenotype_represented",
               "model_identifier", "model_file", "model_library", "n_hmo_reactions", "products_exportable", "notes")]

# The phenotype typed in above is a claim about the model, so it is checked against what the model can export.
chk <- data.frame(
  strain = lit$name_in_text,
  phenotype = tab$phenotype_represented,
  butyrate = grepl("butyrate", tab$products_exportable),
  lactate = grepl("lactate", tab$products_exportable),
  n_hmo = tab$n_hmo_reactions,
  stringsAsFactors = FALSE
)
cat("\nphenotype against the model repertoire:\n")
print(chk)
bad <- (chk$phenotype == "Butyrate production" & !chk$butyrate) |
  (chk$phenotype == "Lactate production" & !chk$lactate) |
  (chk$phenotype == "HMO catabolism" & chk$n_hmo == 0)
if (any(bad)) {
  cat("rows whose stated phenotype the model does not support:", paste(chk$strain[bad], collapse = ", "), "\n")
  stop("A stated phenotype is not supported by the reconstruction; correct the table")
}

# ---- Column labels ---------------------------------------------------------------------------------------------
# Applied after the phenotype gate above, which reads the columns by their working names. The denominator of the
# HMO count and the status of the product column are carried in the label itself, so neither can be read out of
# context.
labels <- c(
  name_in_text = "Name used here",
  current_name = "Strain, current nomenclature",
  previous_name = "Strain, previous nomenclature",
  status = "Status",
  clinically_evaluated_counterpart = "Clinically evaluated strain represented",
  phenotype_represented = "Metabolic phenotype represented",
  model_identifier = "Model code used in this work",
  model_file = "Model file",
  model_library = "Model library",
  n_hmo_reactions = "HMO exchange reactions carried, of the eight quantified",
  products_exportable = "Fermentation products the reconstruction can export, capability bound",
  notes = "Notes")
if (!all(names(tab) %in% names(labels))) {
  cat("columns with no label:", paste(setdiff(names(tab), names(labels)), collapse = ", "), "\n")
  stop("Add the missing labels before writing")
}
names(tab) <- unname(labels[names(tab)])

# ---- Write -----------------------------------------------------------------------------------------------------
chr <- sapply(tab, is.character)
if (any(sapply(tab[, chr, drop = FALSE], function(x) any(grepl("[\t\r\n]", x))))) {
  stop("A field holds a separator; the table would not parse")
}
write.table(tab, "Table_candidate_strains.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwritten Table_candidate_strains.txt  rows:", nrow(tab), " columns:", ncol(tab), "\n")

# ---- Legend, to paste below the table in the supplementary file -------------------------------------------------
cat("\n---- legend ----\n")
cat("The seven candidate intervention strains, the strains they represent, and the reconstruction used for each.\n")
cat("Nomenclature for the three lactobacilli follows Zheng et al. REF; the remaining names are unchanged. Status\n")
cat("distinguishes strains in commercial probiotic use from taxonomic reference strains used here as metabolic\n")
cat("proxies, and no inference about the clinical use of any individual strain is intended. Model code is the\n")
cat("identifier used in the analysis scripts; model file is the reconstruction loaded, which is the file provided\n")
cat("in the accompanying repository. The HMO column counts how many of the eight quantified HMO exchange\n")
cat("reactions the reconstruction carries. The final column lists the fermentation products for which the\n")
cat("reconstruction has a non-zero capability bound under the breast milk medium with biomass unconstrained, and\n")
cat("is therefore a statement about the reconstruction and not a prediction of the flux it carries in a\n")
cat("simulation. Two of the reconstructions also serve as resident reconstructions of sequence variants in the\n")
cat("cohort, and the notes record which.\n")
cat("\nCitations to insert in place of REF: Zheng et al. 2020 for the lactobacilli; the 2020 ESPGHAN position\n")
cat("paper; Sela et al. 2008 for the ATCC 15697 reference genome; the BGN4 human trial; Rosander et al. 2008 for\n")
cat("the SD2112 plasmids and DSM 17938; Maldonado et al. 2012 for CECT5716; Frese et al. 2017 for EVC001; and the\n")
cat("EFSA BIOHAZ opinion on C. butyricum.\n")