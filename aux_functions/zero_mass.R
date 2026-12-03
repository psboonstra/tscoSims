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
#               zeroed by coincident cutpoints, i.e. when it is unobserved in
#               BOTH arms -- or by the A coefficient diverging, which happens
#               iff ALL of an arm's observations sit in the lowest category
#               (b -> +Inf zeroes every higher category in that arm) or all in
#               the highest (b -> -Inf zeroes every lower one). With K >= 3 an
#               arm entirely in one extreme category is negligible at these n;
#               the rule matters for the binary stage below.
#   cppo        the departure at the last cutpoint gives each arm its own last
#               cutpoint (a_{K-1} unexposed, a_{K-1} - gamma exposed), so the
#               two categories that cutpoint bounds are arm-specific: the
#               departure category K-2 empty in an arm closes that arm's
#               spacing (the existing boundary case, reached exactly by the
#               constrained fitter, mass moving down to K-3); the TOP category
#               K-1 empty in an arm sends that arm's last cutpoint to +Inf
#               (gamma -> +Inf for the exposed arm, a_{K-1} -> -Inf with gamma
#               tracking for the unexposed), zeroing the top cell with its
#               mass moving to K-2 -- VGAM stops at a finite gamma and leaves
#               a tiny top probability, a stopping-rule artifact exactly like
#               MR's. Categories below K-2 follow PO's rule.
#   mr          every non-baseline category has its own A coefficient, so an
#               empty (arm, category) cell is zeroed. An empty (arm, baseline)
#               cell zeroes it too, through all the other logits' A
#               coefficients diverging together. Any category empty in both
#               arms is dropped by VGAM and carried at zero.
#   tsco        stage 1 is PO over the lower levels, conditional on Y < C: PO's
#               rule on that arm's stage-1 observations. Stage 2 is over the
#               collapsed outcome {Y < C, C, ..., K-1}: with a multinomial
#               stage 2 and >= 2 upper levels, MR's rule (an empty (arm, upper
#               level) cell is zeroed; the collapsed lower class is the
#               baseline); otherwise PO's rule on the collapsed categories.
#               The case that bites: at C = K - 1 stage 2 is a single-cutpoint
#               (binary) model, and the top level EMPTY IN ONE ARM is exactly
#               "all of that arm's stage-2 observations in the lowest
#               collapsed category" -- the stage-2 A coefficient has no finite
#               MLE and Pr(Y = K-1 | that arm, w) -> 0 for every w. Under a
#               baseline with a rare top category this is common (3-4% of
#               datasets at n = 200 when Pr(Y = K-1 | A = 1) ~ 0.035). An
#               earlier version of this rule said "only global absence" for a
#               PO stage 2, which was wrong for exactly this case: the fitter
#               stopped at a finite coefficient and the replicate scored a
#               finite, large KL (0.2-0.4 against a median of 0.03) or, once,
#               underflowed to Inf -- a stopping-rule artifact of the kind
#               this file exists to remove.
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
# PO's one-sided rule over an ordered set of category BLOCKS. `blocks` is a
# list of level-name vectors in increasing order (a block with several levels
# is a collapsed category, e.g. the lower partition in a TsCO stage 2). For
# each arm whose observations over these blocks all lie in the first block,
# every level of the later blocks is zeroed in that arm; all in the last block
# zeroes every level of the earlier blocks. Arms with no observations over the
# blocks are left alone (the stage has no information about them).
po_one_sided_cells <- function(cnt, blocks) {
  zm <- matrix(FALSE, nrow = nrow(cnt), ncol = ncol(cnt), dimnames = dimnames(cnt))
  m <- length(blocks)
  if (m < 2L) return(zm)
  block_cnt <- t(sapply(blocks, function(lv) colSums(cnt[lv, , drop = FALSE])))   # m x 2
  for (arm in colnames(cnt)) {
    tot <- sum(block_cnt[, arm])
    if (tot == 0L) next
    if (block_cnt[1L, arm] == tot) zm[unlist(blocks[-1L]), arm] <- TRUE
    if (block_cnt[m, arm] == tot) zm[unlist(blocks[-m]), arm] <- TRUE
  }
  zm
}

zero_mass_cells <- function(dat, levels_y,
                            class = c("po", "mr", "cppo", "tsco"),
                            departure_level = levels_y[length(levels_y) - 1L],
                            upper_levels = NULL, stage2 = NULL) {
  class <- match.arg(class)
  cnt <- training_cell_counts(dat, levels_y)
  empty <- cnt == 0L                                 # (level, arm) empty
  global <- rowSums(cnt) == 0L                        # level absent in both arms

  zm <- matrix(global, nrow = nrow(cnt), ncol = 2L, dimnames = dimnames(cnt))
  each_level <- as.list(levels_y)

  if (class == "po") {
    zm <- zm | po_one_sided_cells(cnt, each_level)
  } else if (class == "mr") {
    zm <- zm | empty
  } else if (class == "cppo") {
    zm <- zm | po_one_sided_cells(cnt, each_level)
    arm_specific <- c(departure_level, levels_y[length(levels_y)])
    zm[arm_specific, ] <- zm[arm_specific, ] | empty[arm_specific, ]
  } else if (class == "tsco") {
    if (is.null(upper_levels) || length(upper_levels) == 0L) {
      stop("zero_mass_cells(class = 'tsco') needs `upper_levels`.")
    }
    lower_levels <- setdiff(levels_y, upper_levels)
    # stage 1: PO over the lower levels, on the observations with Y < C
    zm <- zm | po_one_sided_cells(cnt, as.list(lower_levels))
    # stage 2: over {lower (one block), C, ..., K-1}
    blocks2 <- c(list(lower_levels), as.list(upper_levels))
    if (identical(stage2, "multinomial") && length(upper_levels) >= 2L) {
      zm[upper_levels, ] <- zm[upper_levels, ] | empty[upper_levels, ]
      # the collapsed lower class is MR's baseline: empty in an arm -> zeroed
      low_empty <- colSums(cnt[lower_levels, , drop = FALSE]) == 0L
      zm[lower_levels, low_empty] <- TRUE
    } else {
      zm <- zm | po_one_sided_cells(cnt, blocks2)
    }
  }
  zm
}

# Expand a (level, arm) cell matrix to a row-wise logical matrix for the rows
# of `test_dat`, matched to arms by `test_dat$A`. `cols` are the column names
# of the probability matrix the result is applied to; a column that is not a
# level name (the collapsed lower class of a TsCO stage 2) is flagged in an arm
# iff every level it collapses is.
zero_rows <- function(cells, test_dat, cols, collapsed = NULL) {
  z <- matrix(FALSE, nrow = nrow(test_dat), ncol = length(cols), dimnames = list(NULL, cols))
  for (arm in c("0", "1")) {
    rows <- which(test_dat$A == as.numeric(arm))
    if (length(rows) == 0L) next
    for (j in seq_along(cols)) {
      lv <- if (!is.null(collapsed) && identical(cols[j], collapsed$label)) collapsed$levels else cols[j]
      z[rows, j] <- all(cells[lv, arm])
    }
  }
  z
}

# Set the flagged entries of a probability matrix to exactly zero and
# renormalize the rows. A row whose remaining mass underflowed to zero gets
# its mass on the single unflagged column -- which is what the one-sided PO
# rule leaves: the arm's observations are all in one block, the coefficient
# diverges, and that block takes probability one at every w. Several unflagged
# columns with no remaining mass cannot come from these rules on the
# response scale and are an error (the multinomial case is handled on the log
# scale by mr_limit_probs(), never here).
zero_and_renorm <- function(p, zero) {
  p[zero] <- 0
  rs <- rowSums(p)
  bad <- which(rs == 0)
  for (i in bad) {
    keep <- which(!zero[i, ])
    if (length(keep) != 1L) {
      stop("zero mass removed all of a row's mass with ", length(keep), " unflagged categories left; ",
           "the limit must be taken on the log scale for this class.")
    }
    p[i, keep] <- 1
    rs[i] <- 1
  }
  p / rs
}

# The limit of a baseline-category (multinomial) logit model when `zero` cells
# are sent to zero, taken ON THE LOG SCALE. `eta` is the n x (m - 1) matrix of
# log(p_k / p_ref) that VGAM returns with type = "link", for the categories
# `cats[-1]` (cats[1] is the reference); `zero` is n x m. Flagged log-weights
# are set to -Inf and the rest renormalized with a row-wise max subtracted, so
# a row whose UNflagged categories had underflowed to zero on the response
# scale (seen at the outer quadrature nodes, where a fit with a diverging A
# coefficient also carries an absurd W slope: logits of +1200) comes back as
# a proper distribution rather than an all-zero row.
mr_limit_probs <- function(eta, cats, zero) {
  logw <- cbind(0, as.matrix(eta))
  colnames(logw) <- cats
  logw[zero] <- -Inf
  mx <- apply(logw, 1, max)
  if (any(!is.finite(mx))) stop("mr_limit_probs: a row has every category flagged.")
  p <- exp(logw - mx)
  p / rowSums(p)
}

# Push p_hat to the limit implied by `cells` on the response scale (PO-type
# classes): flagged (level, arm) entries exactly zero, rows renormalized, the
# one-sided case handled by zero_and_renorm().
apply_zero_mass <- function(p_hat, test_dat, cells, levels_y) {
  if (!is.matrix(p_hat) || !any(cells)) return(p_hat)
  zero_and_renorm(p_hat, zero_rows(cells, test_dat, levels_y))
}

# CPPO's limit. A flagged top cell is the last cutpoint running to +Inf in
# that arm, which moves the top category's mass into K-2 (the cumulative
# probabilities below are untouched), not a proportional renormalization.
# Everything else (the departure category, which the constrained fitter has
# already put at zero up to rounding; global absence) goes through
# apply_zero_mass().
cppo_zero_mass_limit <- function(p_hat, test_dat, cells, levels_y) {
  if (!is.matrix(p_hat) || !any(cells)) return(p_hat)
  K <- length(levels_y)
  top <- levels_y[K]; below <- levels_y[K - 1L]
  for (arm in c("0", "1")) {
    if (!cells[top, arm]) next
    rows <- which(test_dat$A == as.numeric(arm))
    p_hat[rows, below] <- p_hat[rows, below] + p_hat[rows, top]
    p_hat[rows, top] <- 0
  }
  apply_zero_mass(p_hat, test_dat, cells, levels_y)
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
