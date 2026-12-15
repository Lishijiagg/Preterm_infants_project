# ==================================================================================================================
# Random seed of a subject, shared by every arm of this study.
#
# The seed is derived from the subject identifier, so it differs between subjects by construction and is identical
# across the arms of one subject. Holding it identical across arms is what makes the paired comparisons rest on
# common random numbers.
#
# A small number of subjects do not complete under the default offset. Their simulation stops inside the organism
# loop of a single time step and makes no further progress: the log stops at a fixed organism index, the step that
# preceded it had completed in the usual time, and the behaviour repeats across independent submissions of the same
# task, so the stall is a property of the combination of seed, community and medium rather than of the amount of
# wall time available. Raising the wall time does not resolve it. A different seed produces a different initial
# layout and does resolve it.
#
# The offset is a property of the subject, not of the arm: every arm of a subject listed here is run with the same
# offset, so the paired comparisons of these subjects remain seed matched. Since seeds already differ between
# subjects, an offset that varies by subject leaves every comparison reported unaffected.
#
# Any change to the medium or to the community size re-rolls which subjects stall, so this list is specific to the
# media and abundance table it was determined with. The subjects below were determined with the Smilowitz based
# oligosaccharide concentrations and the 191 row abundance table.
# ==================================================================================================================

seed_offsets <- c(
  SP_22 = 2,   # base_breast stalled at organism 968 of 10000 under offset 1
  HC_11 = 2,   # base_breast stalled at organism 1483 of 1809 under offset 1
  SP_3  = 2    # hmo_formula stalled at organism 883 of 10000 under offset 1
)

subject_seed <- function(Ind) {
  offset <- if (Ind %in% names(seed_offsets)) seed_offsets[[Ind]] else 1
  rep <- as.integer(Sys.getenv("SEED_REP", "0"))
  sum(utf8ToInt(Ind)) + offset + rep
}
