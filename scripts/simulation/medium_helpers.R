# ==================================================================================================================
# medium_helpers.R
#
# Shared medium construction for the BacArena simulation arms of this project. Sourced by each simulate_arena_*.R
# script so that the host absorption rule, the oligosaccharide exemption and the personalised supplement logic are
# defined once rather than repeated across scripts.
#
# Two behaviours differ from the earlier implementation.
#
#   1. Intact oligosaccharides are exempt from the host absorption rule. The defining property of human milk
#      oligosaccharides is that the infant cannot hydrolyse them, which is why they reach the colon essentially
#      unchanged, so reducing them to 5 percent of their medium concentration is not justified. Free L-fucose is a
#      monosaccharide degradation product and is therefore not exempt, although it is one of the thirteen
#      oligosaccharide exchange reactions carried by the breast milk medium.
#
#   2. A substrate identified as growth-limiting is raised to the supplement target whether or not it is already
#      present in the medium. The earlier implementation added only the substrates absent from the medium, which
#      left every substrate identified as present but insufficient unchanged.
#
# Depends on BacArena being loaded by the calling script. Base R only otherwise.
# ==================================================================================================================


# ---- Host absorption ---------------------------------------------------------------------------------------------

# Substrates above absorption_floor are reduced to 1 / absorption_div of their medium concentration, representing
# host uptake in the small intestine before the residue reaches the colon.
absorption_div   <- 20
absorption_floor <- 1e-3

# The twelve intact oligosaccharide exchange reactions carried by the breast milk medium. EX_fuc_L(e) is
# deliberately absent from this vector: free L-fucose is a monosaccharide and is absorbed by the host like any
# other digestible nutrient.
hmo_exempt <- c(
  "EX_2fuclac(e)",       # 2'-FL
  "EX_3fuclac(e)",       # 3'-FL
  "EX_lacnttr(e)",       # LNT
  "EX_lacnnttr(e)",      # LNnT
  "EX_3slac(e)",         # 3'-SL
  "EX_6slac(e)",         # 6'-SL
  "EX_dfuclac(e)",       # DFL
  "EX_lacdfucttr(e)",    # LDFT
  "EX_lacnfucpt_i(e)",   # LNFP I
  "EX_lacnhx(e)",        # LNH
  "EX_neulacnttr_b(e)",  # LST-b
  "EX_lntri_ii(e)"       # LNT II
)


#' Concentration a substrate reaches in the arena
#'
#' @param reaction Character vector of exchange reaction identifiers.
#' @param value    Numeric vector of medium concentrations, in mM.
#' @param exempt   Exchange reactions not subject to the host absorption rule.
#' @return Numeric vector of arena concentrations, in mM.
arena_concentration <- function(reaction, value, exempt = hmo_exempt) {
  ifelse(reaction %in% exempt | value <= absorption_floor, value, value / absorption_div)
}


#' Add a medium to an arena, applying the host absorption rule
#'
#' @param arena  A BacArena Arena object.
#' @param medium A data frame whose first column holds exchange reaction identifiers and whose second column holds
#'               concentrations in mM. Further columns are ignored.
#' @param exempt Exchange reactions not subject to the host absorption rule.
#' @return The arena with every substrate added.
add_medium_to_arena <- function(arena, medium, exempt = hmo_exempt) {
  ex   <- as.character(medium[, 1])
  val  <- as.numeric(medium[, 2])
  smax <- arena_concentration(ex, val, exempt)
  for (i in seq_along(ex)) {
    arena <- addSubs(object = arena, smax = smax[i], mediac = ex[i],
                     unit = "mM", addAnyway = TRUE)
  }
  arena
}


# ---- Personalised supplement -------------------------------------------------------------------------------------

#' Build a personalised medium from a base medium and a set of predicted limiting substrates
#'
#' Every predicted substrate is brought to supp_target. Substrates already present below that concentration are
#' raised to it; substrates absent from the medium are added at it; substrates already at or above it are left
#' unchanged.
#'
#' supp_target is the concentration in the medium before host absorption, so a supplemented substrate still passes
#' through the absorption rule like any other digestible nutrient. The concentration reaching the community is
#' therefore supp_target / absorption_div.
#'
#' @param base_medium A data frame whose first two columns are exchange reaction identifiers and concentrations.
#' @param predicted   Character vector of exchange reaction identifiers predicted to be growth-limiting.
#' @param supp_target Target medium concentration, in mM.
#' @return A two-column data frame, carrying the counts n_predicted, n_added and n_raised as attributes.
build_supplemented_medium <- function(base_medium, predicted, supp_target) {
  med <- base_medium[, 1:2]
  colnames(med) <- c("EXCHANGE.REACTION", "MOLECULAR.CONCENTRATION.IN.TOTAL")
  med$EXCHANGE.REACTION <- as.character(med$EXCHANGE.REACTION)
  med$MOLECULAR.CONCENTRATION.IN.TOTAL <- as.numeric(med$MOLECULAR.CONCENTRATION.IN.TOTAL)

  predicted <- unique(as.character(predicted))

  present  <- intersect(predicted, med$EXCHANGE.REACTION)
  idx      <- match(present, med$EXCHANGE.REACTION)
  n_raised <- sum(med$MOLECULAR.CONCENTRATION.IN.TOTAL[idx] < supp_target)
  med$MOLECULAR.CONCENTRATION.IN.TOTAL[idx] <-
    pmax(med$MOLECULAR.CONCENTRATION.IN.TOTAL[idx], supp_target)

  absent <- setdiff(predicted, med$EXCHANGE.REACTION)
  if (length(absent) > 0) {
    med <- rbind(med, data.frame(
      EXCHANGE.REACTION                = absent,
      MOLECULAR.CONCENTRATION.IN.TOTAL = rep(supp_target, length(absent)),
      stringsAsFactors                 = FALSE))
  }

  attr(med, "n_predicted") <- length(predicted)
  attr(med, "n_added")     <- length(absent)
  attr(med, "n_raised")    <- n_raised
  med
}


#' One-line report of what a supplemented medium changed
#'
#' @param medium A medium returned by build_supplemented_medium.
#' @param ...    Labels printed before the counts, for example the subject identifier and the medium name.
report_supplement <- function(medium, ...) {
  cat(..., ": ",
      attr(medium, "n_predicted"), " predicted, ",
      attr(medium, "n_added"),     " absent and added, ",
      attr(medium, "n_raised"),    " present and raised\n", sep = "")
  invisible(medium)
}


# ---- Pre-flight check --------------------------------------------------------------------------------------------

#' Preview the concentrations a medium will reach inside the arena
#'
#' Intended as a check before submitting an array. With no reactions named, the most concentrated substrates are
#' shown.
#'
#' @param medium    A data frame as accepted by add_medium_to_arena.
#' @param reactions Optional character vector of exchange reaction identifiers to show.
#' @param n         Number of rows to show when reactions is NULL.
#' @param exempt    Exchange reactions not subject to the host absorption rule.
#' @return A data frame with the medium concentration, the arena concentration and the exemption flag.
preview_medium <- function(medium, reactions = NULL, n = 12, exempt = hmo_exempt) {
  ex  <- as.character(medium[, 1])
  val <- as.numeric(medium[, 2])
  out <- data.frame(
    reaction = ex,
    medium   = val,
    arena    = arena_concentration(ex, val, exempt),
    exempt   = ex %in% exempt,
    stringsAsFactors = FALSE)
  if (!is.null(reactions)) {
    out <- out[out$reaction %in% reactions, , drop = FALSE]
  } else {
    out <- out[order(-out$arena), , drop = FALSE][seq_len(min(n, nrow(out))), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}
