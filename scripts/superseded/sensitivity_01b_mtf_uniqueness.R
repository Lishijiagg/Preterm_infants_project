# ================================================================================================== #
# Sensitivity analysis 1b: is the mtf solution unique?
#
# Why this is separate from sensitivity_01
#   The simulation solves with sec_obj = "mtf", so at each time step the flux distribution is the one
#   that minimises total flux among all distributions achieving the optimal biomass. That is a much
#   smaller solution set than the FBA optimal face, which is what the obligate mode of
#   sensitivity_01 bounds. Reporting the obligate interval as the degeneracy of the simulation would
#   therefore overstate it, sometimes by a lot.
#
#   The capability mode of sensitivity_01 is unaffected and remains the certificate for the
#   categorical claims: a maximum of zero with biomass free is a hard negative under any secondary
#   objective. This script handles the remaining question, which is whether the mtf flux values
#   themselves are pinned down.
#
# Method
#   An LP with a non-unique optimum has an optimal face with more than one vertex, and which vertex
#   the simplex method returns depends on the order in which it encounters the columns. Permuting the
#   reactions of a model produces a mathematically identical LP presented in a different column
#   order. If the mtf optimum is unique, every permutation returns the same exchange fluxes. If it is
#   not, permutations disagree, and the spread across permutations is a direct measure of how much
#   the reported flux could have differed.
#
#   Disagreement is proof of degeneracy. Agreement is strong evidence of uniqueness rather than proof,
#   since a finite set of permutations cannot enumerate every vertex. That distinction is worth
#   stating plainly in the manuscript rather than glossing.
#
# Prerequisites
#   Same workspace as sensitivity_01. Additionally requires that optimizeProb(m, algorithm = 'mtf')
#   runs, which it must, since the simulation depends on it.
#
# Runtime
#   n_perm x 2 media x ~156 models mtf solves. With n_perm = 6 that is about 1900 solves. Minutes.
#
# Output
#   sensitivity/mtf_uniqueness.rds
#   Supplementary_Table_S22b.txt
#   console verdict: the proportion of exchange fluxes that are uniquely determined
# ================================================================================================== #

library(sybil)
library(dplyr)
library(tidyr)
library(tibble)

dir.create('sensitivity', showWarnings = FALSE)

n_perm = 6              # first is the identity permutation, so five genuine re-orderings
perm_seed = 20260929
rel_tol = 1e-6          # two fluxes agree if they differ by less than this, relative to the larger

target_reactions = c(scfas, unname(hmo_reactions))

# -------------------------------------------------------------------------------------------------- #
# Reordering the columns of a modelorg. The stoichiometric matrix, the bounds, the objective and the
# reaction identifiers all have to move together. Fields that do not enter the LP are permuted too
# where they exist, so that the returned object stays internally consistent if inspected.
# -------------------------------------------------------------------------------------------------- #
permute_model = function(model, perm) {
  m = model
  sybil::S(m)          = sybil::S(model)[, perm, drop = FALSE]
  sybil::lowbnd(m)     = sybil::lowbnd(model)[perm]
  sybil::uppbnd(m)     = sybil::uppbnd(model)[perm]
  sybil::obj_coef(m)   = sybil::obj_coef(model)[perm]
  sybil::react_id(m)   = sybil::react_id(model)[perm]
  rn = try(sybil::react_name(model), silent = TRUE)
  if (!inherits(rn, 'try-error') && length(rn) == length(perm)) sybil::react_name(m) = rn[perm]
  rr = try(sybil::react_rev(model), silent = TRUE)
  if (!inherits(rr, 'try-error') && length(rr) == length(perm)) sybil::react_rev(m) = rr[perm]
  m
}

# -------------------------------------------------------------------------------------------------- #
# mtf flux of the target exchanges under one permutation. Fluxes are returned against the original
# reaction identifiers, so the permutation is invisible to the caller.
# -------------------------------------------------------------------------------------------------- #
mtf_exchange_flux = function(model, reactions, perm = NULL) {
  m = if (is.null(perm)) model else permute_model(model, perm)
  sol = try(sybil::optimizeProb(m, algorithm = 'mtf'), silent = TRUE)
  if (inherits(sol, 'try-error') || sol@lp_stat != 5) {
    return(tibble(reaction = reactions, flux = NA_real_, total_flux = NA_real_, ok = FALSE))
  }
  fd  = sybil::getFluxDist(sol)
  rid = sybil::react_id(m)
  idx = match(reactions, rid)
  tibble(reaction = reactions,
         flux = ifelse(is.na(idx), NA_real_, fd[idx]),
         total_flux = sol@lp_obj,
         ok = TRUE)
}

run_permutation_set = function(model_list, medium_label, reactions = target_reactions) {
  bind_rows(lapply(names(model_list), function(nm) {
    model = model_list[[nm]]
    nr = length(sybil::react_id(model))
    set.seed(perm_seed)
    perms = c(list(NULL), lapply(seq_len(n_perm - 1), function(i) sample.int(nr)))
    bind_rows(lapply(seq_along(perms), function(k) {
      mtf_exchange_flux(model, reactions, perms[[k]]) %>%
        mutate(perm_id = k, model = nm, medium = medium_label, .before = 1)
    }))
  }))
}

message('Probiotic strains, breast milk medium')
mtf_pro_breast  = run_permutation_set(PRO_cons_breast,  'Breast')
message('Probiotic strains, formula medium')
mtf_pro_formula = run_permutation_set(PRO_cons_formula, 'Formula')

mtf_pro = bind_rows(mtf_pro_breast, mtf_pro_formula) %>%
  mutate(strain = unname(pro_labels[model]))

run_residents = TRUE
if (run_residents) {
  message('Resident models, breast milk medium (', length(breast_con_GEMs_list), ' models)')
  mtf_res_breast  = run_permutation_set(breast_con_GEMs_list,  'Breast')
  message('Resident models, formula medium')
  mtf_res_formula = run_permutation_set(formula_con_GEMs_list, 'Formula')
  mtf_res = bind_rows(mtf_res_breast, mtf_res_formula)
} else {
  mtf_res = NULL
}

mtf_all = bind_rows(mtf_pro %>% mutate(set = 'Probiotic'),
                    if (!is.null(mtf_res)) mtf_res %>% mutate(set = 'Resident', strain = model))
saveRDS(mtf_all, 'sensitivity/mtf_uniqueness.rds')

# ================================================================================================== #
# Verdicts
# ================================================================================================== #

# -------------------------------------------------------------------------------------------------- #
# Sanity check first. Every permutation is the same LP, so the minimised total flux must agree across
# permutations to solver tolerance. If it does not, something in permute_model is wrong and nothing
# below can be trusted.
# -------------------------------------------------------------------------------------------------- #
total_flux_check = mtf_all %>%
  filter(ok) %>%
  distinct(set, medium, model, perm_id, total_flux) %>%
  group_by(set, medium, model) %>%
  summarise(spread = max(total_flux) - min(total_flux),
            rel_spread = spread / pmax(abs(max(total_flux)), 1e-12), .groups = 'drop')

cat('\n--- Sanity check: spread of the mtf objective across permutations ---\n')
print(summary(total_flux_check$rel_spread))
if (max(total_flux_check$rel_spread, na.rm = TRUE) > 1e-6) {
  warning('The mtf objective is not identical across permutations. ',
          'permute_model is not producing an equivalent LP; stop and fix before interpreting.')
}

# -------------------------------------------------------------------------------------------------- #
# Uniqueness per model x medium x reaction. A flux is treated as determined when its spread across
# permutations is negligible relative to its own magnitude, and separately when it is zero in every
# permutation, which is the case that matters most for the categorical claims.
# -------------------------------------------------------------------------------------------------- #
perm_ok = mtf_all %>%
  filter(ok) %>%
  distinct(set, medium, model, perm_id, total_flux) %>%
  group_by(set, medium, model) %>%
  mutate(ref = median(total_flux),
         keep = total_flux >= 0 &
           abs(total_flux - ref) <= pmax(1e-6, 1e-4 * abs(ref))) %>%
  ungroup() %>%
  select(set, medium, model, perm_id, keep)

mtf_all_clean = mtf_all %>%
  left_join(perm_ok, by = c('set','medium','model','perm_id')) %>%
  filter(is.na(keep) | keep)

cat('dropped permutations:', sum(!perm_ok$keep), 'of', nrow(perm_ok), '\n')

abs_tol = 1e-6          # comfortably above the GLPK feasibility tolerance of 1e-7

mtf_all = readRDS('sensitivity/mtf_uniqueness.rds')

uniqueness = mtf_all_clean %>%
  filter(ok, !is.na(flux)) %>%
  group_by(set, strain, medium, reaction) %>%
  summarise(n_perm_ok = n(), f_min = min(flux), f_max = max(flux),
            f_ref = flux[perm_id == 1][1], .groups = 'drop') %>%
  mutate(across(c(f_min, f_max, f_ref), ~ ifelse(abs(.x) < abs_tol, 0, .x)),
         spread = f_max - f_min,
         scale = pmax(abs(f_min), abs(f_max)),
         rel_spread = ifelse(scale > 0, spread / scale, 0),
         sign_stable = sign(f_min) == sign(f_max),
         class = case_when(scale == 0 ~ 'always zero',
                           spread < abs_tol ~ 'determined',
                           rel_spread < 1e-6 ~ 'determined',
                           sign_stable ~ 'sign determined, magnitude varies',
                           TRUE ~ 'sign varies'),
         compound = case_when(
           reaction %in% names(scfa_flux_labels) ~ unname(scfa_flux_labels[reaction]),
           reaction %in% unname(hmo_reactions)   ~ names(hmo_reactions)[match(reaction, hmo_reactions)],
           TRUE ~ reaction))

uniqueness_summary = uniqueness %>% count(set, medium, class) %>%
  group_by(set, medium) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
print(uniqueness_summary, n = 40)
print(uniqueness %>% filter(class %in% c('sign determined, magnitude varies','sign varies')) %>%
        arrange(desc(rel_spread)) %>%
        select(set, strain, medium, compound, f_ref, f_min, f_max, rel_spread, class), n = 50)

# -------------------------------------------------------------------------------------------------- #
# The reactions that are not determined. These are the ones whose reported median net flux is
# solution dependent, and the manuscript should attribute them qualitatively rather than by
# magnitude. An empty table here is the best possible outcome.
# -------------------------------------------------------------------------------------------------- #
degenerate_exchanges = uniqueness %>%
  filter(class %in% c('sign determined, magnitude varies', 'sign varies')) %>%
  arrange(desc(rel_spread)) %>%
  select(set, strain, medium, compound, f_ref, f_min, f_max, rel_spread, class)

cat('\n--- Exchange fluxes that move between permutations ---\n')
print(degenerate_exchanges, n = 50)

# -------------------------------------------------------------------------------------------------- #
# The four claims again, now under mtf rather than over the FBA face.
# -------------------------------------------------------------------------------------------------- #
claim_butyrate_mtf = uniqueness %>%
  filter(set == 'Probiotic', compound == 'Butyrate') %>%
  select(strain, medium, f_ref, f_min, f_max, class) %>%
  arrange(medium, desc(f_ref))

claim_propionate_mtf = uniqueness %>%
  filter(set == 'Probiotic', compound == 'Propionate') %>%
  select(strain, medium, f_ref, f_min, f_max, class) %>%
  arrange(medium, strain)

claim_hmo_mtf = uniqueness %>%
  filter(set == 'Probiotic', reaction %in% unname(hmo_reactions)) %>%
  group_by(strain, medium) %>%
  summarise(n_uptake = sum(f_max < 0),
            n_any_nonzero = sum(class != 'always zero'),
            .groups = 'drop') %>%
  arrange(medium, desc(n_uptake))

cat('\n--- Butyrate, mtf flux per strain ---\n');   print(claim_butyrate_mtf, n = 20)
cat('\n--- Propionate, mtf flux per strain ---\n'); print(claim_propionate_mtf, n = 20)
cat('\n--- HMO uptake, mtf flux per strain ---\n'); print(claim_hmo_mtf, n = 20)

# -------------------------------------------------------------------------------------------------- #
# Supplementary table
# -------------------------------------------------------------------------------------------------- #
supp_table_S22b = uniqueness %>%
  filter(set == 'Probiotic') %>%
  select(Strain = strain, Medium = medium, Compound = compound, Reaction = reaction,
         `mtf flux` = f_ref, `Min across permutations` = f_min,
         `Max across permutations` = f_max, `Relative spread` = rel_spread,
         Classification = class) %>%
  arrange(Medium, Strain, Compound)

write.table(supp_table_S22b, file = 'Supplementary_Table_S22b.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)
