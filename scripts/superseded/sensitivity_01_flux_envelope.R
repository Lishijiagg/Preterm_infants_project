# ================================================================================================== #
# Sensitivity analysis 1: alternate-optima envelope of the exchange fluxes
#
# Purpose
#   The flux attribution reported in Results sections 2, 4 and 6 is read off a single optimal solution
#   returned by the LP solver at each time step. Linear programs of this kind normally admit a whole
#   face of alternate optima, so a reviewer is entitled to ask whether a different optimal solution
#   would have given a different attribution. This script answers that question at the level where it
#   can be answered exactly, by bounding what each exchange flux COULD have been rather than reporting
#   what one particular solution happened to give.
#
#   Two bounds are computed per model per medium.
#
#     capability : biomass is left free and the exchange flux is minimised and maximised over the
#                  entire feasible space allowed by the medium. A maximum of zero here is a hard
#                  negative: the strain cannot secrete that product under any optimal or suboptimal
#                  solution, at any time step, in any simulation. This is the bound that certifies
#                  statements of the form "strain X was the only producer of Y".
#
#     obligate   : biomass is pinned at its optimum and the exchange flux is minimised. A minimum
#                  above zero is a hard positive: whenever the strain grows at its maximum rate it
#                  must secrete that product. This certifies statements of the form "X produced Y".
#
#   Fluxes whose capability maximum is positive but whose obligate minimum is zero are the degenerate
#   cases. For those the reported median net flux is solution dependent and the manuscript should
#   report the attribution qualitatively rather than by magnitude.
#
# Prerequisites
#   Run after Part 1 and Part 5 of major_script.R, with these objects in the workspace:
#     breast_con_GEMs_list, formula_con_GEMs_list   resident models constrained to each medium
#     PRO_cons_breast, PRO_cons_formula             the seven probiotic models, same constraints
#     scfas, hmo_reactions, pro_labels              defined in Part 0
#
# Runtime
#   Roughly 15 exchanges x 2 directions x 2 modes x 2 media x ~156 models = 37k small LPs.
#   Expect minutes, not hours, on glpk. No re-simulation is required.
#
# Output
#   sensitivity/flux_envelope_raw.rds        full table, every model x medium x reaction
#   sensitivity/Supplementary_Table_S22.txt  the probiotic subset, for the manuscript
#   console verdicts for the four structural claims listed at the bottom
# ================================================================================================== #

library(sybil)
library(dplyr)
library(tidyr)
library(tibble)

dir.create('sensitivity', showWarnings = FALSE)

target_reactions = c(scfas, unname(hmo_reactions))

# -------------------------------------------------------------------------------------------------- #
# Core routine. Returns one row per requested reaction. A reaction absent from the model is reported
# as present = FALSE with NA bounds, which is a stronger negative than a zero bound and is kept
# distinct from it on purpose.
# -------------------------------------------------------------------------------------------------- #
exchange_envelope = function(model, reactions, mode = c('capability', 'obligate'),
                             tol = 1e-9) {
  mode = match.arg(mode)
  rid  = sybil::react_id(model)
  bm   = which(sybil::obj_coef(model) != 0)
  
  out = tibble(reaction = reactions, present = reactions %in% rid,
               min_flux = NA_real_, max_flux = NA_real_,
               biomass = NA_real_, status = NA_character_)
  
  opt = try(sybil::optimizeProb(model), silent = TRUE)
  if (inherits(opt, 'try-error') || opt@lp_stat != 5) {
    out$status = 'infeasible_base'
    return(out)
  }
  out$biomass = opt@lp_obj
  
  work = model
  if (mode == 'obligate') {
    if (opt@lp_obj < 1e-6) {
      out$status = 'no_growth'
      return(out)
    }
    # Pinning the lower bound rather than fixing both bounds keeps the LP feasible when the solver
    # returns an objective value a few ulp below the true optimum.
    work = sybil::changeBounds(work, react = bm, lb = opt@lp_obj * (1 - 1e-6))
  }
  
  for (i in which(out$present)) {
    idx = match(reactions[i], rid)
    m2  = sybil::changeObjFunc(work, react = idx, obj_coef = 1)
    lo  = try(sybil::optimizeProb(m2, lpdir = 'min'), silent = TRUE)
    hi  = try(sybil::optimizeProb(m2, lpdir = 'max'), silent = TRUE)
    if (!inherits(lo, 'try-error') && lo@lp_stat == 5) out$min_flux[i] = lo@lp_obj
    if (!inherits(hi, 'try-error') && hi@lp_stat == 5) out$max_flux[i] = hi@lp_obj
    out$status[i] = 'ok'
  }
  # Values within solver tolerance of zero are reported as zero. Leaving them at 1e-13 would make
  # every "cannot secrete" verdict below read as a vanishingly small positive.
  out = out %>%
    mutate(min_flux = ifelse(abs(min_flux) < tol, 0, min_flux),
           max_flux = ifelse(abs(max_flux) < tol, 0, max_flux))
  out
}

run_envelope_set = function(model_list, medium_label, reactions = target_reactions) {
  bind_rows(lapply(names(model_list), function(nm) {
    bind_rows(
      exchange_envelope(model_list[[nm]], reactions, 'capability') %>% mutate(mode = 'capability'),
      exchange_envelope(model_list[[nm]], reactions, 'obligate')   %>% mutate(mode = 'obligate')
    ) %>% mutate(model = nm, medium = medium_label, .before = 1)
  }))
}

# -------------------------------------------------------------------------------------------------- #
# The seven introduced strains first. These carry the four claims that the manuscript states
# categorically, so they are the ones that have to be certified.
# -------------------------------------------------------------------------------------------------- #
message('Probiotic strains, breast milk medium')
pro_env_breast  = run_envelope_set(PRO_cons_breast,  'Breast')
message('Probiotic strains, formula medium')
pro_env_formula = run_envelope_set(PRO_cons_formula, 'Formula')

# 脚本逻辑链，补进 sensitivity_01
PRO_cons_formula_hmo = GEMs_constraint(GEMs_list = PRO_GEMs, diet = new_formula_hmo)  # 改成实际的对象名

pro_env_formula_hmo = run_envelope_set(PRO_cons_formula_hmo, 'Formula+HMO') %>%
  mutate(strain = unname(pro_labels[model]))

pro_env_formula_hmo %>%
  filter(reaction %in% unname(hmo_reactions), mode == 'capability') %>%
  group_by(strain) %>%
  summarise(n_present = sum(present),
            n_can_take_up = sum(present & min_flux < 0, na.rm = TRUE), .groups = 'drop') %>%
  arrange(desc(n_can_take_up))

pro_envelope = bind_rows(pro_env_breast, pro_env_formula, pro_env_formula_hmo) %>%
  mutate(strain = unname(pro_labels[model]),
         sub = case_when(
           reaction %in% names(scfa_flux_labels) ~ unname(scfa_flux_labels[reaction]),
           reaction %in% unname(hmo_reactions)   ~ names(hmo_reactions)[match(reaction, hmo_reactions)],
           TRUE ~ reaction))

saveRDS(pro_envelope, 'sensitivity/flux_envelope_probiotics.rds')

# -------------------------------------------------------------------------------------------------- #
# The resident community models. Slower because there are ~149 of them, and only needed to support
# the community-level attribution statements in section 2. Set run_residents to FALSE to skip.
# -------------------------------------------------------------------------------------------------- #
run_residents = TRUE

if (run_residents) {
  message('Resident models, breast milk medium (', length(breast_con_GEMs_list), ' models)')
  res_env_breast  = run_envelope_set(breast_con_GEMs_list,  'Breast')
  message('Resident models, formula medium')
  res_env_formula = run_envelope_set(formula_con_GEMs_list, 'Formula')
  resident_envelope = bind_rows(res_env_breast, res_env_formula)
  saveRDS(resident_envelope, 'sensitivity/flux_envelope_residents.rds')
}

# ================================================================================================== #
# Verdicts on the four structural claims
# ================================================================================================== #

# Claim 1. "C. butyricum was the only butyrate producer among the seven probiotic strains."
# Certified if the capability maximum of EX_but(e) is zero, or the reaction is absent, for the other six.
claim_butyrate = pro_envelope %>%
  filter(reaction == 'EX_but(e)', mode == 'capability') %>%
  select(strain, medium, present, max_flux) %>%
  mutate(can_secrete = present & max_flux > 0) %>%
  arrange(medium, desc(can_secrete), strain)

# Claim 2. "None of the seven probiotic strains showed flux through the propionate exchange reaction."
claim_propionate = pro_envelope %>%
  filter(reaction == 'EX_ppa(e)', mode == 'capability') %>%
  select(strain, medium, present, min_flux, max_flux) %>%
  mutate(any_flux = present & (max_flux > 0 | min_flux < 0)) %>%
  arrange(medium, strain)

# Claim 3. "Only B. infantis and B. bifidum showed uptake fluxes for the eight HMO exchange reactions."
# Uptake is a negative flux, so the capability minimum is the bound that matters.
claim_hmo = pro_envelope %>%
  filter(reaction %in% unname(hmo_reactions), mode == 'capability') %>%
  group_by(strain, medium) %>%
  summarise(n_hmo_present = sum(present),
            n_hmo_can_take_up = sum(present & min_flux < 0, na.rm = TRUE),
            .groups = 'drop') %>%
  arrange(medium, desc(n_hmo_can_take_up))

# Claim 4. Which of C. butyricum's reported secretions are obligate rather than solution dependent.
claim_cbu_obligate = pro_envelope %>%
  filter(strain == 'C.butyricum', reaction %in% scfas) %>%
  select(sub, medium, mode, min_flux, max_flux) %>%
  pivot_wider(names_from = mode, values_from = c(min_flux, max_flux)) %>%
  mutate(verdict = case_when(
    max_flux_capability == 0                       ~ 'cannot secrete',
    min_flux_obligate  >  0                        ~ 'obligate secretion',
    max_flux_obligate  >  0                        ~ 'possible, solution dependent',
    TRUE                                           ~ 'no secretion at optimum'))

print(claim_butyrate,     n = 20)
print(claim_propionate,   n = 20)
print(claim_hmo,          n = 20)
print(claim_cbu_obligate, n = 20)

# -------------------------------------------------------------------------------------------------- #
# Degeneracy summary across all probiotic strain x reaction pairs. This is the number the manuscript
# needs in order to say how much of the attribution is structural. A pair is "determined" when the
# obligate interval has collapsed to a point, and "degenerate" when it has not.
# -------------------------------------------------------------------------------------------------- #
degeneracy_summary = pro_envelope %>%
  filter(mode == 'obligate', present, status == 'ok') %>%
  mutate(width = max_flux - min_flux,
         class = case_when(width < 1e-6            ~ 'determined',
                           min_flux > 0            ~ 'sign determined, magnitude free',
                           max_flux < 0            ~ 'sign determined, magnitude free',
                           TRUE                    ~ 'sign free')) %>%
  count(medium, class) %>%
  group_by(medium) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

print(degeneracy_summary)

# -------------------------------------------------------------------------------------------------- #
# Supplementary table. One row per strain x medium x compound, giving both envelopes.
# -------------------------------------------------------------------------------------------------- #
supp_table_S22 = pro_envelope %>%
  filter(mode == 'capability', status == 'ok' | !present) %>%
  select(Strain = strain, Medium = medium, Compound = sub, Reaction = reaction,
         `In model` = present, `Minimum flux` = min_flux, `Maximum flux` = max_flux) %>%
  arrange(Medium, Strain, Compound)

write.table(supp_table_S22, file = 'Supplementary_Table_S22.txt',
            sep = '\t', quote = FALSE, row.names = FALSE)
