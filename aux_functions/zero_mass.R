# Zero mass: cells the MLE assigns probability EXACTLY zero, and why it matters.
#
# THE PROBLEM
# -----------
# KL regret is +Inf whenever a fitted probability is zero where the truth is
# positive -- deliberately, see prob_kl(). But three of the fitters here stop
# SHORT of zero when the maximum-likelihood answer IS zero:
#
#   mr        an empty (arm, category) training cell means that category's
#             A coefficient has no finite MLE (quasi-complete separation).
#             VGAM's IRLS walks it toward -Inf until the deviance stops
#             changing and reports convergence at, e.g., -26 -- a fitted cell
#             probability of 1e-14. Tighten the tolerance and it keeps going.
#   cppo      VGAM at the boundary of the CPPO space stops with slack ~1e-7
#             on the active face; the constrained MLE has slack exactly 0.
#   tsco      with stage2 = "multinomial" the upper-level stage is an MR and
#             inherits MR's separation.
#
# Left alone, the same replicate would score KL = 0.04 or KL = Inf depending
# on which engine ran and where it stopped. That is an artifact of a stopping
# rule, not a property of the model. The honest value is the limit: Inf.
#
# THE RULE, CLASS BY CLASS
# ------------------------
# A class puts zero mass on an (arm, category) cell iff it has a parameter
# direction along which that cell's probability -> 0 with the likelihood
# non-decreasing. Which cells those are is a property of the class:
#
#   po          parallel cutpoints tie both arms together; a category can be
#               zeroed only by coincident cutpoints, i.e. only when it is
#               unobserved in BOTH arms.
#   cppo        as PO for every category except the departure category, which
#               has its own parameter in the exposed arm (gamma) and its own
#               face in the unexposed arm (the cutpoint spacing s_M, which can
#               close while gamma keeps the exposed cell open). So: the
#               departure category empty in EITHER arm zeroes that arm's cell;
#               any category empty in both arms is zeroed as PO.
#   mr          every non-baseline category has its own A coefficient, so an
#               empty (arm, category) cell is zeroed. An empty (arm, baseline)
#               cell zeroes it too, through all the other logits' A
#               coefficients diverging together. Any category empty in both
#               arms is dropped by VGAM and carried at zero.
#   tsco        stage 1 is PO (parallel): only global absence. Stage 2 over the
#               upper levels: PO -> only global absence; multinomial -> MR's
#               rule on the upper levels. (At C = "5" the upper partition is a
#               single level and only global absence applies.)
#
# These rules are exact for zero mass INDUCED BY AN EMPTY ARM-CATEGORY CELL.
# Separation along the continuous covariate W is a second mechanism, not tied
# to arm sparsity and vanishingly rare at these n; it is not modeled
# structurally but is watched empirically through `min_train_prob`, the
# smallest fitted probability on any observed training row, which the
# processor reports whenever it is tiny without a structural flag.
#
# WHAT IS DONE WITH IT
# --------------------
# The method wrappers compute the flagged cells from the training table and
# their class, then set p_hat to the LIMIT: flagged cells exactly zero, rows
# renormalized. For cppo the direct fitter is used for prediction whenever
# VGAM's fit is at the boundary, which reaches the limit exactly rather than
# renormalizing an approximation. RPS and Brier move by ~1e-13; KL becomes Inf
# where it should be. `zero_mass` and `n_zero_mass_cells` are recorded per
# replicate so the processor can verify KL is infinite exactly when the flag
# is set, and report the rate.
#
# Nothing is dropped. This is a description of what each class does with an
# empty cell, and one of the study's findings: the two classes with a
# cell-specific parameter zero an empty cell; the parallel classes cannot.

# Counts of the training outcome by (level, arm). Levels x 2 matrix, columns
# "0" (unexposed) and "1" (exposed).
training_cell_counts <- function(dat, levels_y) {
  y <- factor(as.character(dat$Y), levels = levels_y)
  a <- factor(dat$A, levels = c(0, 1))
  tab <- table(y, a)
  m <- matrix(as.integer(tab), nrow = length(levels_y), ncol = 2L,
              dimnames = list(levels_y, c("0", "1")))
  m
}

# Levels x 2 logical matrix: TRUE where the class's MLE puts exactly zero mass.
#
# `class` is one of "po", "mr", "cppo", "tsco". For "tsco" supply
# `upper_levels` and `stage2` from the fitted object. `departure_level` for
# cppo defaults to the study's last-cutpoint departure, level K - 1.
zero_mass_cells <- function(dat, levels_y,
                            class = c("po", "mr", "cppo", "tsco"),
                            departure_level = levels_y[length(levels_y) - 1L],
                            upper_levels = NULL, stage2 = NULL) {
  class <- match.arg(class)
  cnt <- training_cell_counts(dat, levels_y)
  empty <- cnt == 0L                                 # (level, arm) empty
  global <- rowSums(cnt) == 0L                        # level absent in both arms

  zm <- matrix(global, nrow = nrow(cnt), ncol = 2L, dimnames = dimnames(cnt))

  if (class == "mr") {
    zm <- zm | empty
  } else if (class == "cppo") {
    zm[departure_level, ] <- zm[departure_level, ] | empty[departure_level, ]
  } else if (class == "tsco") {
    if (identical(stage2, "multinomial") && length(upper_levels) >= 2L) {
      zm[upper_levels, ] <- zm[upper_levels, ] | empty[upper_levels, ]
    }
  }
  # "po": global only.
  zm
}

# Push p_hat to the limit implied by `cells`: flagged (level, arm) entries are
# set to exactly zero and each row is renormalized. Rows are matched to arms by
# `test_dat$A`. A row whose entire mass would be removed is left untouched
# (cannot happen for these classes, guarded anyway).
apply_zero_mass <- function(p_hat, test_dat, cells, levels_y) {
  if (!is.matrix(p_hat) || !any(cells)) return(p_hat)
  p <- p_hat
  for (arm in c("0", "1")) {
    lv <- levels_y[cells[, arm]]
    if (length(lv) == 0L) next
    rows <- which(test_dat$A == as.numeric(arm))
    if (length(rows) == 0L) next
    p[rows, lv] <- 0
    rs <- rowSums(p[rows, , drop = FALSE])
    ok <- rs > 0
    p[rows[ok], ] <- p[rows[ok], , drop = FALSE] / rs[ok]
  }
  p
}

# Smallest fitted probability on an observed training row -- the empirical
# backstop for zero mass the structural rule does not cover.
min_train_prob <- function(p_train, dat, levels_y) {
  if (!is.matrix(p_train)) return(NA_real_)
  idx <- match(as.character(dat$Y), levels_y)
  ok <- !is.na(idx) & idx <= ncol(p_train)
  if (!any(ok)) return(NA_real_)
  min(p_train[cbind(which(ok), idx[ok])])
}

# Tag text for the warnings column.
zero_mass_tag <- function(method, cells, levels_y) {
  if (!any(cells)) return(character())
  parts <- character()
  for (arm in c("0", "1")) {
    lv <- levels_y[cells[, arm]]
    if (length(lv)) parts <- c(parts, sprintf("A=%s: level(s) %s", arm, paste(lv, collapse = ",")))
  }
  sprintf("%s: zero mass at %s -- KL is infinite by the class's own MLE", method, paste(parts, collapse = "; "))
}
