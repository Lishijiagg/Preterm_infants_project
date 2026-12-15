# ================================================================================================== #
# Sensitivity analysis 2, stage A: does the choice of strain within a genus change the repertoire?
#
# Purpose
#   Each genus-level ASV was assigned to the first unused strain of that genus in descending order of
#   abundance. For Bifidobacterium this matters more than for other genera, because the HMO conclusions
#   in sections 3, 4 and 6 depend on which oligosaccharide exchange reactions the assigned model
#   carries, and because the manuscript rests an internal control on B. lactis BB-12 lacking them.
#
#   Re-simulating under alternative assignments is expensive. This stage is the cheap screen that
#   decides whether it is necessary at all. It reads every Bifidobacterium model available in both
#   libraries and tabulates which of the eight quantified HMO exchanges and seven fermentation
#   product exchanges each one carries.
#
#   Decision rule for stage B (sensitivity_03):
#     If every candidate strain for a given ASV carries the same HMO exchange set, the assignment
#     cannot have changed any HMO result and no re-simulation is needed for that ASV.
#     If the candidates differ, that ASV enters stage B.
#
# Prerequisites
#   Run after Part 1 of major_script.R. Uses readMATmod_fix, hmo_reactions, scfas, hmo_dir,
#   ASV_GEM_map and the AGORA2 directory. Set agora_dir below to the AGORA2 .mat location.
#
# Output
#   sensitivity/bifido_repertoire.txt      every Bifidobacterium model x reaction
#   sensitivity/assignment_alternatives.txt per resident ASV, the candidates and whether they differ
#   console verdict on the BB-12 internal control
# ================================================================================================== #

library(dplyr)
library(tidyr)
library(tibble)
library(stringr)

dir.create('sensitivity', showWarnings = FALSE)

# CHECK THIS PATH before running. hmo_dir is defined in Part 0; agora_dir is not.
agora_dir = "/zfs/omics/personal/sli/qiime2_analysis/AGORA2/mat"

target_reactions = c(scfas, unname(hmo_reactions))

# -------------------------------------------------------------------------------------------------- #
# Reading a model only to ask which reactions it carries does not need the full sybil object, but
# readMATmod_fix is already validated against this library so it is reused rather than reimplemented.
# -------------------------------------------------------------------------------------------------- #
reaction_repertoire = function(path, reactions = target_reactions) {
  m = try(readMATmod_fix(path), silent = TRUE)
  if (inherits(m, 'try-error')) {
    return(tibble(reaction = reactions, present = NA, readable = FALSE))
  }
  tibble(reaction = reactions, present = reactions %in% sybil::react_id(m), readable = TRUE)
}

scan_library = function(dir_path, pattern, library_label) {
  files = list.files(dir_path, pattern = '\\.mat$', full.names = TRUE)
  files = files[grepl(pattern, basename(files), ignore.case = TRUE)]
  message(library_label, ': ', length(files), ' models matching "', pattern, '"')
  bind_rows(lapply(files, function(f) {
    reaction_repertoire(f) %>%
      mutate(model_file = basename(f),
             strain = sub('\\.mat$', '', basename(f)),
             library = library_label, .before = 1)
  }))
}

# -------------------------------------------------------------------------------------------------- #
# Stage A1. Every Bifidobacterium model in both libraries.
# -------------------------------------------------------------------------------------------------- #
bifido_hmo   = scan_library(hmo_dir,   '^Bifidobacterium', 'Shaaban HMO-extended')
bifido_agora = scan_library(agora_dir, '^Bifidobacterium', 'AGORA2 original')

bifido_repertoire = bind_rows(bifido_hmo, bifido_agora) %>%
  mutate(compound = case_when(
    reaction %in% names(scfa_flux_labels) ~ unname(scfa_flux_labels[reaction]),
    reaction %in% unname(hmo_reactions)   ~ names(hmo_reactions)[match(reaction, hmo_reactions)],
    TRUE ~ reaction),
    class = ifelse(reaction %in% unname(hmo_reactions), 'HMO', 'Fermentation product'))

bifido_wide = bifido_repertoire %>%
  filter(class == 'HMO') %>%
  select(library, strain, compound, present) %>%
  pivot_wider(names_from = compound, values_from = present) %>%
  mutate(n_hmo = rowSums(across(all_of(hmo_levels)), na.rm = TRUE)) %>%
  arrange(library, desc(n_hmo), strain)

write.table(bifido_wide, file = 'sensitivity/bifido_repertoire.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)

print(bifido_wide, n = 100)

# -------------------------------------------------------------------------------------------------- #
# Stage A2. The BB-12 internal control.
#
# The manuscript argues that B. lactis BB-12 gained no colonisation advantage from HMO because it
# lacks the degradation pathways, in contrast with B. infantis and B. bifidum. That argument is
# sound only if the absence is a property of the organism rather than of the library. If no
# B. animalis reconstruction in either library carries any HMO exchange, the honest statement is
# that the library provides no HMO-extended B. animalis model, which is a limitation and must be
# written as one.
# -------------------------------------------------------------------------------------------------- #
animalis_check = bifido_wide %>%
  filter(grepl('animalis|lactis', strain, ignore.case = TRUE))

cat('\n--- B. animalis / B. lactis models and their HMO exchange counts ---\n')
print(animalis_check, n = 50)

if (nrow(animalis_check) == 0) {
  cat('\nVERDICT: no B. animalis model found in either library under this pattern.\n',
      'Check the file naming before concluding.\n')
} else if (all(animalis_check$n_hmo == 0)) {
  cat('\nVERDICT: no B. animalis reconstruction in either library carries any of the eight HMO\n',
      'exchanges. The BB-12 contrast is therefore a property of the model library, not a\n',
      'demonstrated property of the strain. State this in the Discussion as a limitation.\n')
} else {
  cat('\nVERDICT: at least one B. animalis reconstruction carries HMO exchanges. The BB-12\n',
      'result is strain specific and the manuscript must say which reconstruction was used\n',
      'and why, since an alternative choice would have changed the internal control.\n')
}

# -------------------------------------------------------------------------------------------------- #
# Stage A3. For each resident Bifidobacterium ASV, which strains were candidates at assignment time,
# and would any of them have given a different HMO repertoire?
#
# The assignment rule was: within a genus, take strains in descending abundance order and give each
# ASV the first strain not already taken. The candidate set for an ASV is therefore every strain of
# that genus present in the library. This reconstructs that set and asks whether the repertoire is
# invariant across it.
# -------------------------------------------------------------------------------------------------- #
resident_bifido = ASV_GEM_map %>%
  filter(grepl('Bifidobacterium', Genus, ignore.case = TRUE)) %>%
  select(ASV_ID, Genus, strain, renamed_gem)

cat('\n--- Resident Bifidobacterium ASVs and their assigned strains ---\n')
print(head(resident_bifido, 50))

# Repertoire of the strains actually assigned, taken from whichever library supplied each model.
assigned_repertoire = bifido_wide %>%
  filter(strain %in% resident_bifido$strain)

candidate_spread = bifido_wide %>%
  group_by(library) %>%
  summarise(n_models = n(),
            n_hmo_min = min(n_hmo), n_hmo_max = max(n_hmo),
            n_distinct_repertoires = n_distinct(do.call(paste, across(all_of(hmo_levels)))),
            .groups = 'drop')

cat('\n--- Spread of HMO repertoires among candidate Bifidobacterium strains ---\n')
print(candidate_spread)

if (nrow(assigned_repertoire) > 0 &&
    all(candidate_spread$n_distinct_repertoires == 1)) {
  cat('\nVERDICT: every candidate Bifidobacterium strain carries the same HMO exchange set.\n',
      'Strain choice within the genus cannot have changed any HMO result and stage B is not\n',
      'required for Bifidobacterium.\n')
} else {
  cat('\nVERDICT: candidate strains differ in their HMO exchange sets. Stage B re-simulation is\n',
      'required. Use sensitivity_03 with the alternative assignments written below.\n')
}

write.table(resident_bifido %>% left_join(bifido_wide, by = 'strain'),
            file = 'sensitivity/assignment_alternatives.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)

# -------------------------------------------------------------------------------------------------- #
# Stage A4. The same screen for Bacteroidetes, which carries the other half of the HMO division of
# labour reported in section 3. Run this only if A3 shows that strain choice matters, since the
# Bacteroides genus has many more models and the scan is correspondingly slower.
# -------------------------------------------------------------------------------------------------- #
run_bacteroides = FALSE

if (run_bacteroides) {
  bacteroides_hmo = scan_library(hmo_dir, '^Bacteroides', 'Shaaban HMO-extended')
  bacteroides_wide = bacteroides_hmo %>%
    filter(reaction %in% unname(hmo_reactions)) %>%
    mutate(compound = names(hmo_reactions)[match(reaction, hmo_reactions)]) %>%
    select(strain, compound, present) %>%
    pivot_wider(names_from = compound, values_from = present) %>%
    mutate(n_hmo = rowSums(across(all_of(hmo_levels)), na.rm = TRUE)) %>%
    arrange(desc(n_hmo), strain)
  write.table(bacteroides_wide, file = 'sensitivity/bacteroides_repertoire.txt',
              sep = '\t', quote = FALSE, row.names = FALSE)
  print(bacteroides_wide, n = 100)
}
