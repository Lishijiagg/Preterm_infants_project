# ================================================================================================== #
# Sensitivity analysis 5: which organisms drive the (S)-lactate synergy?
#
# Why this decides the question
#   sensitivity_04 showed that the synergy significant on (S)-lactate (adjusted p = 0.0074) is not
#   significant on pooled lactate (adjusted p = 0.062). sensitivity_01b showed that the enantiomer
#   split is not determined by mtf for a number of strains. The (S)-lactate result is defensible if
#   and only if the increase under the combined intervention comes from organisms whose enantiomer
#   assignment is determined, so this script decomposes the synergy term by organism and checks each
#   contributor against the degeneracy classification.
#
# Naming, which the first version of this script got wrong
#   The uniqueness table labels the seven introduced strains by their short display names (B.infantis)
#   while the flux tables label them by their model identifiers (PRO_BINF). Matching on a cleaned
#   organism string therefore silently failed for all seven, and since the introduced strains are the
#   largest contributors the verdict came out inverted. The mapping is applied explicitly below and a
#   check reports any contributor that could not be classified, so a future mismatch is visible rather
#   than silent.
#
# Prerequisites
#   formula_ext, hmo_ext, hmo_pro_ext and the probiotic-arm extraction, plus `uniqueness` in the
#   workspace. That object must be the version produced AFTER the absolute-tolerance correction; the
#   original classification in sensitivity_01b treated fluxes of order 1e-13 as sign changes and
#   would overstate the degenerate share here.
#
# Output
#   Console ranking of the organisms contributing to the (S)-lactate synergy, annotated with whether
#   each one's enantiomer assignment is determined, and the share of the total each class carries.
#   sensitivity/lactate_synergy_sources.txt
# ================================================================================================== #

library(dplyr)
library(tidyr)

dir.create('sensitivity', showWarnings = FALSE)

formula_pro_ext_name = 'formula_pro_ext'          # CHECK
formula_pro_ext_obj  = get(formula_pro_ext_name)

lac_L = 'EX_lac_L(e)'     # (S)-lactate
lac_D = 'EX_lac_D(e)'     # (R)-lactate

stopifnot(exists('uniqueness'), exists('pro_labels'))

# -------------------------------------------------------------------------------------------------- #
# Net lactate flux of every organism in each of the four arms. complete() fills the organisms absent
# from an arm with zero, which is what the synergy decomposition needs: a probiotic contributes
# nothing to the two arms it was not added to, and that zero is a real zero rather than a missing
# value.
# -------------------------------------------------------------------------------------------------- #
arm_flux = bind_rows(
  formula_ext$flux         %>% mutate(Arm = 'Formula'),
  hmo_ext$flux             %>% mutate(Arm = 'HMO'),
  formula_pro_ext_obj$flux %>% mutate(Arm = 'Probiotic'),
  hmo_pro_ext$flux         %>% mutate(Arm = 'Both')) %>%
  filter(rea %in% c(lac_L, lac_D), ID %in% preterm_ids) %>%
  group_by(Arm, ID, spec, rea) %>%
  summarise(net = sum(mflux, na.rm = TRUE), .groups = 'drop') %>%
  complete(Arm, ID, spec, rea, fill = list(net = 0))

# -------------------------------------------------------------------------------------------------- #
# The synergy term decomposed by organism. It is additive over organisms because the community flux
# of a product is the sum of its members' exchange fluxes, so each organism's contribution to the
# synergy is its own combined-arm flux minus what the two single-agent arms would have predicted.
# -------------------------------------------------------------------------------------------------- #
synergy_by_org = arm_flux %>%
  pivot_wider(names_from = Arm, values_from = net, values_fill = 0) %>%
  mutate(HMO_effect = HMO - Formula,
         Pro_effect = Probiotic - Formula,
         Both_effect = Both - Formula,
         Synergy = Both_effect - (HMO_effect + Pro_effect))

org_ranking = synergy_by_org %>%
  group_by(rea, spec) %>%
  summarise(n_subjects = n_distinct(ID[abs(Synergy) > 0]),
            total_synergy = sum(Synergy),
            median_synergy = median(Synergy),
            .groups = 'drop') %>%
  group_by(rea) %>%
  mutate(share = 100 * total_synergy / sum(total_synergy[total_synergy > 0])) %>%
  ungroup() %>%
  mutate(compound = ifelse(rea == lac_L, '(S)-Lactate', '(R)-Lactate'))

# ================================================================================================== #
# Classification of each contributor
# ================================================================================================== #

# -------------------------------------------------------------------------------------------------- #
# Two naming systems have to be reconciled. Resident models appear in the uniqueness table as file
# names (ASV006_Staphylococcus_sp_HMSC070D05.mat) and in the flux tables as organism names
# (Staphylococcus_sp_HMSC070D05); stripping the ASV prefix and the extension aligns them. The seven
# introduced strains appear as display labels (B.infantis) and as model identifiers (PRO_BINF), which
# no string cleaning can reconcile, so pro_labels is used directly.
# -------------------------------------------------------------------------------------------------- #
clean_name = function(x) {
  x %>% sub('^ASV[0-9]+_', '', .) %>% sub('\\.mat$', '', .) %>% tolower()
}

# Key used for matching: the display label for an introduced strain, the cleaned organism name
# otherwise. Applied identically to both sides.
to_key = function(x) {
  ifelse(x %in% names(pro_labels), unname(pro_labels[x]), clean_name(x))
}

degenerate_keys = uniqueness %>%
  filter(compound %in% c('(R)-Lactate', '(S)-Lactate'),
         class %in% c('sign varies', 'sign determined, magnitude varies')) %>%
  distinct(set, strain) %>%
  mutate(key = ifelse(set == 'Probiotic', strain, clean_name(strain))) %>%
  pull(key) %>% unique()

# Every key that the uniqueness table knows about at all, so that a contributor absent from it is
# reported as unclassified rather than defaulting to determined.
known_keys = uniqueness %>%
  filter(compound %in% c('(R)-Lactate', '(S)-Lactate')) %>%
  distinct(set, strain) %>%
  mutate(key = ifelse(set == 'Probiotic', strain, clean_name(strain))) %>%
  pull(key) %>% unique()

swap_keys = uniqueness %>%
  filter(compound %in% c('(R)-Lactate', '(S)-Lactate'), class == 'sign varies') %>%
  distinct(set, strain) %>%
  mutate(key = ifelse(set == 'Probiotic', strain, clean_name(strain))) %>%
  pull(key) %>% unique()

org_ranking = org_ranking %>%
  mutate(enantiomer_assignment = case_when(
    match_key %in% swap_keys  ~ 'label unreliable',
    match_key %in% known_keys ~ 'label reliable',
    TRUE                       ~ 'unclassified'))

# -------------------------------------------------------------------------------------------------- #
# Matching audit. Any contributor landing in 'unclassified' carries weight that the verdict cannot
# account for, so its share is reported rather than being absorbed into either class.
# -------------------------------------------------------------------------------------------------- #
match_audit = org_ranking %>%
  filter(compound == '(S)-Lactate', total_synergy > 0) %>%
  group_by(enantiomer_assignment) %>%
  summarise(n_organisms = n(), total = sum(total_synergy), .groups = 'drop') %>%
  mutate(pct = round(100 * total / sum(total), 1))

cat('\n--- Matching audit: every positive contributor must be classified ---\n')
print(match_audit)

unclassified = org_ranking %>%
  filter(compound == '(S)-Lactate', total_synergy > 0, enantiomer_assignment == 'unclassified') %>%
  arrange(desc(total_synergy)) %>%
  select(spec, match_key, n_subjects, total_synergy, share)

if (nrow(unclassified) > 0) {
  cat('\n--- Contributors not found in the uniqueness table ---\n')
  print(unclassified, n = 30)
}

# ================================================================================================== #
# The decision
# ================================================================================================== #
top_S = org_ranking %>%
  filter(compound == '(S)-Lactate', total_synergy > 0) %>%
  arrange(desc(total_synergy)) %>%
  select(spec, n_subjects, total_synergy, share, enantiomer_assignment)

cat('\n--- Organisms contributing positively to the (S)-lactate synergy ---\n')
print(top_S, n = 25)

verdict = match_audit

cat('\n--- Share of the positive (S)-lactate synergy by assignment status ---\n')
print(verdict)

# -------------------------------------------------------------------------------------------------- #
# The classification of the largest contributors in full, since a single organism carrying most of
# the signal decides the question on its own and its class should be read directly rather than
# through an aggregate.
# -------------------------------------------------------------------------------------------------- #
top_detail = org_ranking %>%
  filter(compound == '(S)-Lactate', total_synergy > 0) %>%
  arrange(desc(total_synergy)) %>%
  slice_head(n = 6) %>%
  left_join(uniqueness %>%
              filter(compound %in% c('(R)-Lactate', '(S)-Lactate')) %>%
              mutate(key = ifelse(set == 'Probiotic', strain, clean_name(strain))) %>%
              select(key, medium, uniq_compound = compound, f_ref, f_min, f_max, class),
            by = c('match_key' = 'key')) %>%
  select(spec, share, uniq_compound, medium, f_ref, f_min, f_max, class)

cat('\n--- Enantiomer classification of the six largest contributors ---\n')
print(top_detail, n = 40)

write.table(org_ranking, file = 'sensitivity/lactate_synergy_sources.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)
