# Puts a matrix of predicted probabilities into the canonical outcome-level
# column order, inserting a zero column for any declared level the backend
# did not return.
#
# WHY ZERO, AND WHY BY LABEL
# --------------------------
# VGAM drops an outcome level with no observations and returns K - 1 columns.
# The shared policy for such a level (aux_functions/unobserved_levels.R) is to
# fit over the observed support and carry the declared-but-unobserved level at
# zero mass. Zero is not a convention here: it is the maximum-likelihood fitted
# probability of a level that was never observed, in every model class in this
# study. So the missing column is inserted as zero, the replicate stays in the
# prediction denominator, and every method is scored on the same K columns.
#
# Columns are matched BY LABEL. Every backend used here labels its columns with
# the outcome levels (VGAM cumulative and multinomial, tsco, and the direct
# CPPO fitter sets them explicitly), so an unlabeled matrix indicates a calling
# error and is refused rather than relabeled positionally, which could silently
# misassign categories.

align_prob <- function(p, levels_y) {
  p <- as.matrix(p)

  if (is.null(colnames(p))) {
    stop("align_prob: probability matrix has no column labels; cannot align by level.")
  }

  extra <- setdiff(colnames(p), levels_y)
  if (length(extra) > 0L) {
    stop("align_prob: unexpected probability columns: ", paste(extra, collapse = ", "))
  }

  missing <- setdiff(levels_y, colnames(p))
  if (length(missing) > 0L) {
    zeros <- matrix(0, nrow = nrow(p), ncol = length(missing),
                    dimnames = list(NULL, missing))
    p <- cbind(p, zeros)
  }

  p[, levels_y, drop = FALSE]
}

# Validates a probability matrix against the truth it will be scored against.
# Used by score_method() to decide `pred_ok`: a matrix that is the wrong shape,
# non-finite, negative beyond rounding, mislabeled, or whose rows do not sum
# to one is not a prediction and must not enter the accuracy metrics as one.
valid_prob_matrix <- function(p, p_true, tol = 1e-8) {
  if (!is.matrix(p)) return(FALSE)
  if (!identical(dim(p), dim(as.matrix(p_true)))) return(FALSE)
  if (!all(is.finite(p))) return(FALSE)
  if (any(p < -tol)) return(FALSE)
  if (!all(abs(rowSums(p) - 1) <= 1e-6)) return(FALSE)
  cn_true <- colnames(p_true)
  if (!is.null(cn_true) && !identical(colnames(p), cn_true)) return(FALSE)
  TRUE
}
