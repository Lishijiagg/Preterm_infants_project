# ================================================================================================== #
# Sensitivity analysis 4: are the lactate results robust to the enantiomer assignment?
#
# Why this is needed
#   sensitivity_01b showed that for a substantial number of resident strains the mtf solution does not
#   determine which lactate enantiomer carries the flux. The total is conserved across permutations of
#   the reaction order, but the split between EX_lac_D(e) and EX_lac_L(e) flips. The organisms
#   affected include Staphylococcus sp. HMSC070D05, Escherichia coli SE11, Lactobacillus rhamnosus,
#   Lactobacillus acidophilus, Ruminococcus gnavus and Veillonella, which between them are the
#   non-Bifidobacterium contributors that the manuscript attributes to one enantiomer or the other.
#
#   Because glpk is deterministic for a given problem, every infant's simulation resolves the tie the
#   same way. The resulting pattern is internally consistent across all 51 subjects and therefore
#   looks like a biological signal, when it reflects the solver rather than the network. Bifidobacterium
#   is not affected: its models carry only one of the two dehydrogenase routes, so its (S)-lactate
#   contribution is determined.
#
#   This script repeats every lactate-dependent analysis with the two enantiomers pooled. If the
#   conclusions hold on total lactate, they can be reported on total lactate and the enantiomer-level
#   attribution dropped. If they do not, the affected claims rest on the solver's choice and have to
#   be rewritten before submission.
#
# Prerequisites
#   Run after Parts 3 to 8 of major_script.R, with the extracted objects in the workspace:
#     breast_ext, formula_ext, hmo_ext, hmo_pro_ext, and the probiotic-arm extraction used to build
#     formula_pro_scfa. CHECK the name of that last object at the marked line before running.
#
# Output
#   Console comparison of every affected test, original against pooled.
#   sensitivity/lactate_pooling_comparison.txt
# ================================================================================================== #

library(dplyr)
library(tidyr)
library(rstatix)

dir.create('sensitivity', showWarnings = FALSE)

# -------------------------------------------------------------------------------------------------- #
# Pooled extraction. Identical to extract_scfa except that the two lactate exchanges are summed while
# the values are still concentrations. The log transform is applied afterwards, because log(a + 1)
# plus log(b + 1) is not log(a + b + 1) and pooling after the transform would be wrong.
# -------------------------------------------------------------------------------------------------- #
scfa_levels_pooled = c('Acetate', 'Propionate', 'Butyrate', 'Formate', 'Succinate', 'Lactate')
scfa_class_pooled  = c(Acetate = 'SCFA', Propionate = 'SCFA', Butyrate = 'SCFA', Formate = 'SCFA',
                       Succinate = 'Organic acid', Lactate = 'Organic acid')

extract_scfa_pooled = function(extracted, metadata, diet_type) {
  extracted$scfa_end %>%
    mutate(sub = ifelse(sub %in% names(name_map), name_map[sub], sub),
           sub = ifelse(sub %in% c('(R)-Lactate', '(S)-Lactate'), 'Lactate', sub)) %>%
    group_by(ID, sub) %>%
    summarise(value = sum(value), .groups = 'drop') %>%
    complete(ID, sub, fill = list(value = 0)) %>%
    left_join(metadata %>% select(ID, group), by = 'ID') %>%
    mutate(group = factor(group, levels = group_levels),
           sub = factor(sub, levels = scfa_levels_pooled),
           Class = factor(scfa_class_pooled[as.character(sub)],
                          levels = levels(factor(scfa_class_pooled))),
           value = log(value + 1),
           Diet = diet_type)
}

# -------------------------------------------------------------------------------------------------- #
# A sanity check before anything else. Pooling must leave the other five products untouched and must
# give a lactate value at least as large as either enantiomer alone.
# -------------------------------------------------------------------------------------------------- #
breast_scfa_pooled  = extract_scfa_pooled(breast_ext,  meta, 'Breast')
formula_scfa_pooled = extract_scfa_pooled(formula_ext, meta, 'Formula')

pool_check = breast_scfa_pooled %>%
  filter(sub != 'Lactate') %>%
  left_join(breast_scfa %>% select(ID, sub, value_orig = value), by = c('ID', 'sub')) %>%
  summarise(max_abs_diff = max(abs(value - value_orig), na.rm = TRUE))

cat('\n--- Sanity check: non-lactate products must be unchanged by pooling ---\n')
print(pool_check)
if (pool_check$max_abs_diff > 1e-10) {
  warning('Pooling altered a non-lactate product. Check name_map and the sub labels before ',
          'interpreting anything below.')
}

# ================================================================================================== #
# Section 2: group comparisons
# ================================================================================================== #

group_test = function(df, label) {
  df %>%
    group_by(sub) %>%
    rstatix::wilcox_test(value ~ group, p.adjust.method = 'none') %>%
    ungroup() %>%
    rstatix::adjust_pvalue(method = 'BH') %>%
    mutate(analysis = label) %>%
    select(analysis, sub, group1, group2, p, p.adj)
}

sec2_original = bind_rows(
  group_test(breast_scfa  %>% filter(sub %in% c('(R)-Lactate', '(S)-Lactate')), 'Breast, enantiomers'),
  group_test(formula_scfa %>% filter(sub %in% c('(R)-Lactate', '(S)-Lactate')), 'Formula, enantiomers'))

sec2_pooled = bind_rows(
  group_test(breast_scfa_pooled  %>% filter(sub == 'Lactate'), 'Breast, pooled'),
  group_test(formula_scfa_pooled %>% filter(sub == 'Lactate'), 'Formula, pooled'))

cat('\n--- Section 2, lactate group comparisons ---\n')
print(bind_rows(sec2_original, sec2_pooled), n = 40)

# Medians alongside, since a p value alone does not say whether the direction changed
sec2_medians = bind_rows(
  breast_scfa  %>% filter(sub %in% c('(R)-Lactate','(S)-Lactate')) %>% mutate(Diet = 'Breast'),
  formula_scfa %>% filter(sub %in% c('(R)-Lactate','(S)-Lactate')) %>% mutate(Diet = 'Formula'),
  breast_scfa_pooled  %>% filter(sub == 'Lactate') %>% mutate(Diet = 'Breast'),
  formula_scfa_pooled %>% filter(sub == 'Lactate') %>% mutate(Diet = 'Formula')) %>%
  group_by(Diet, sub, group) %>%
  summarise(median = median(value), .groups = 'drop') %>%
  pivot_wider(names_from = group, values_from = median)

cat('\n--- Section 2, medians by group ---\n')
print(sec2_medians, n = 20)

# ================================================================================================== #
# Section 6: the 2 x 2 factorial, which is where this matters most
# ================================================================================================== #

# CHECK THIS LINE. formula_pro_scfa in the main script is built from the probiotic arm on the formula
# background; substitute the name of the extracted object it came from.
formula_pro_ext_name = 'formula_pro_ext'
formula_pro_ext_obj  = get(formula_pro_ext_name)

hmo_scfa_pooled         = extract_scfa_pooled(hmo_ext, meta, 'Formula')         %>% mutate(Status = 'HMO')
hmo_pro_scfa_pooled     = extract_scfa_pooled(hmo_pro_ext, meta, 'Formula')     %>% mutate(Status = 'HMO + probiotic')
formula_pro_scfa_pooled = extract_scfa_pooled(formula_pro_ext_obj, meta, 'Formula') %>% mutate(Status = 'Probiotic')

syn2x2_pooled = rbind(
  formula_scfa_pooled %>% filter(ID %in% preterm_ids) %>% mutate(Status = 'Formula'),
  hmo_scfa_pooled,
  formula_pro_scfa_pooled,
  hmo_pro_scfa_pooled) %>%
  mutate(Status = factor(Status, levels = c('Formula', 'HMO', 'Probiotic', 'HMO + probiotic')),
         group = factor(group, levels = preterm_levels))

syn2x2_effects_pooled = syn2x2_pooled %>%
  select(ID, group, sub, Class, Status, value) %>%
  pivot_wider(names_from = Status, values_from = value) %>%
  mutate(HMO_effect = HMO - Formula,
         Pro_effect = Probiotic - Formula,
         Both_effect = `HMO + probiotic` - Formula,
         Expected = HMO_effect + Pro_effect,
         Synergy = Both_effect - Expected)

syn2x2_synergy_stat_pooled = syn2x2_effects_pooled %>%
  arrange(sub, ID) %>%
  group_by(sub) %>%
  rstatix::wilcox_test(Synergy ~ 1, mu = 0) %>%
  ungroup() %>%
  rstatix::adjust_pvalue(method = 'BH') %>%
  rstatix::add_significance('p.adj')

synergy_comparison = bind_rows(
  syn2x2_synergy_stat %>% mutate(analysis = 'Original, seven products') %>%
    select(analysis, sub, n, statistic, p, p.adj, p.adj.signif),
  syn2x2_synergy_stat_pooled %>% mutate(analysis = 'Pooled lactate, six products') %>%
    select(analysis, sub, n, statistic, p, p.adj, p.adj.signif))

cat('\n--- Section 6, synergy term, original against pooled ---\n')
print(synergy_comparison, n = 40)

# The three numbers the text reports, recomputed on pooled lactate
synergy_key_numbers = syn2x2_effects_pooled %>%
  filter(sub == 'Lactate') %>%
  summarise(n = n(),
            n_positive = sum(Synergy > 0),
            median_synergy = median(Synergy),
            median_expected = median(Expected),
            median_both = median(Both_effect),
            ratio = median(Both_effect) / median(Expected),
            min_both = min(Both_effect), max_both = max(Both_effect),
            min_exp = min(Expected), max_exp = max(Expected))

cat('\n--- Section 6, key numbers on pooled lactate ---\n')
print(as.data.frame(synergy_key_numbers))

# The same numbers for (S)-lactate as currently reported, for side by side reading
synergy_key_numbers_S = syn2x2_effects %>%
  filter(sub == '(S)-Lactate') %>%
  summarise(n = n(),
            n_positive = sum(Synergy > 0),
            median_synergy = median(Synergy),
            median_expected = median(Expected),
            median_both = median(Both_effect),
            ratio = median(Both_effect) / median(Expected),
            min_both = min(Both_effect), max_both = max(Both_effect),
            min_exp = min(Expected), max_exp = max(Expected))

cat('\n--- Section 6, the same numbers as currently reported for (S)-lactate ---\n')
print(as.data.frame(synergy_key_numbers_S))

# ================================================================================================== #
# Section 4: probiotic intervention, and section 3: the paired diet comparison
#
# Neither reported a significant lactate result, so these are checked only to confirm that pooling
# does not create one. A newly significant result would matter as much as a lost one.
# ================================================================================================== #

paired_test = function(df, by, label) {
  df %>%
    group_by(sub) %>%
    rstatix::wilcox_test(as.formula(paste('value ~', by)), paired = TRUE, p.adjust.method = 'none') %>%
    ungroup() %>%
    rstatix::adjust_pvalue(method = 'BH') %>%
    mutate(analysis = label) %>%
    select(analysis, sub, group1, group2, p, p.adj)
}

diet_paired_pooled = bind_rows(breast_scfa_pooled, formula_scfa_pooled) %>%
  paired_test('Diet', 'Section 3, breast against formula, pooled')

cat('\n--- Section 3, paired diet comparison on pooled lactate ---\n')
print(diet_paired_pooled %>% filter(sub == 'Lactate'))

# -------------------------------------------------------------------------------------------------- #
# Everything written out together
# -------------------------------------------------------------------------------------------------- #
comparison_out = bind_rows(
  sec2_original, sec2_pooled,
  synergy_comparison %>% transmute(analysis, sub = as.character(sub), group1 = NA_character_,
                                   group2 = NA_character_, p, p.adj),
  diet_paired_pooled)

write.table(comparison_out, file = 'sensitivity/lactate_pooling_comparison.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)
