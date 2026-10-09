# Scores one fitted method against the truth on the evaluation set. Every
# metric reported by the simulation is defined here and nowhere else.
#
# `fit` is the standardized list returned by any methods/*.R function:
#   fit_ok   (logical)      the model(s) were fit without error
#   p_hat    (matrix or NA) predicted probabilities on test_dat
#   test, stat, df, p_value        the method's PRIMARY test of the A effect
#   test_alt, stat_alt, df_alt, p_value_alt   an alternative test (optional)
#   warnings (character)    warnings raised while fitting
#
# Because p_true is known, every metric below is an *excess risk* relative to
# the oracle, estimated directly rather than through realized outcomes:
#
#   sum_k (p_hat_k - p_k)^2            = excess Brier risk
#   sum_k (F_hat(k) - F(k))^2          = excess ranked probability score
#   sum_k p_k log(p_k / p_hat_k)       = excess log risk (KL)
#
# Brier and KL are invariant to permuting the outcome categories, so neither
# can distinguish an error between adjacent categories from one that moves
# mass across the whole scale. RPS, built on the cumulative probabilities, is
# the ordinal analogue and is the primary accuracy metric here.

# WEIGHTS ON THE EVALUATION ROWS
# ------------------------------
# Every metric here is an expectation over the covariate distribution. There
# are two ways to take it:
#
#   Monte Carlo   draw a large test set from the covariate distribution and
#                 average over its rows. Unbiased, with error O(1/sqrt(n_test)).
#   Quadrature    evaluate on a fixed grid of covariate values and average
#                 against their probability masses. Deterministic.
#
# Because p_true is known in closed form, the expectation over Y is already
# done analytically inside every formula below (it is the sum over k), so the
# only thing left to integrate is X -- and with A binary and W univariate
# normal, that is a two-point sum times a Gauss-Hermite rule. The quadrature
# route is converged to nine significant figures at ten nodes, against ~1% for
# a 20,000-row Monte Carlo test set, so the study uses quadrature
# (sim_functions/eval_setup.R).
#
# `wt` carries the probability mass of each evaluation row and must sum to 1.
# Passing wt = NULL gives the unweighted average, which is the Monte Carlo
# route.
.eval_wt <- function(wt, n, tol = 1e-8) {
  if (is.null(wt)) return(rep(1 / n, n))
  if (length(wt) != n) stop("wt must have one entry per evaluation row.")
  # The documented contract, enforced: a quadrature weight that is NA,
  # negative, or does not integrate to one silently rescales every metric.
  if (!all(is.finite(wt))) stop("wt must be finite.")
  if (any(wt < 0)) stop("wt must be non-negative.")
  if (abs(sum(wt) - 1) > tol) stop(sprintf("wt must sum to 1 (got %.10f).", sum(wt)))
  wt
}

prob_brier <- function(p_hat, p_true, wt = NULL) {
  d <- (as.matrix(p_hat) - as.matrix(p_true))^2
  sum(.eval_wt(wt, nrow(d)) * rowSums(d))
}

prob_rps <- function(p_hat, p_true, wt = NULL) {
  F_hat <- t(apply(as.matrix(p_hat), 1, cumsum))
  F_true <- t(apply(as.matrix(p_true), 1, cumsum))

  K <- ncol(F_true)

  # The final cumulative probability is 1 in both by construction.
  d <- (F_hat[, -K, drop = FALSE] - F_true[, -K, drop = FALSE])^2
  sum(.eval_wt(wt, nrow(d)) * rowSums(d))
}

prob_mae <- function(p_hat, p_true, wt = NULL) {
  d <- abs(as.matrix(p_hat) - as.matrix(p_true))
  sum(.eval_wt(wt, nrow(d)) * rowMeans(d))
}

# No flooring of p_hat. A fit that puts zero probability on a category the
# truth gives positive probability has infinite excess log risk, and that is
# the honest answer: flooring at some eps replaces the infinity with a large
# number that is a pure function of eps, which then dominates any average
# taken over replicates. Summarize this column with the median and report how
# often it is infinite.
prob_kl <- function(p_hat, p_true, wt = NULL) {
  p_hat <- as.matrix(p_hat)
  p_true <- as.matrix(p_true)

  # pred_ok already rejects p_hat < -tol; anything left below zero is rounding
  # and is clamped so that the result is the intended +Inf, never NaN.
  r <- p_true * log(p_true / pmax(p_hat, 0))
  r[p_true == 0] <- 0

  sum(.eval_wt(wt, nrow(r)) * rowSums(r))
}

# MARGINAL RISKS BY ARM. For a probability matrix `p` on the evaluation rows,
# the marginal probability of each category in each arm,
#
#     r_k(a) = E_W[ p_k(a, W) ] = sum_{rows with A = a} wt_i p_ik / sum_{rows with A = a} wt_i,
#
# as a named vector risk_a0_k0, ..., risk_a1_k5 (arm first, then category
# label). Treatment effects on the probability scale -- the risk difference
# r_k(1) - r_k(0) for the top category is the mortality effect of the ECMO
# example -- are formed from these in process_main_results.R. They are the
# one scale on which every model class is comparable: a PO shift, a CPPO
# departure and a TsCO stage-2 effect all live on different logit scales.
# Stored for the fit AND for the truth so that a score file is
# self-describing. `arm` is the A column of the evaluation set.
marginal_risks <- function(p, wt, arm) {
  p <- as.matrix(p)
  wt <- .eval_wt(wt, nrow(p))
  out <- c()
  for (a in c(0, 1)) {
    i <- arm == a
    r <- colSums(wt[i] * p[i, , drop = FALSE]) / sum(wt[i])
    names(r) <- paste0("a", a, "_k", colnames(p))
    out <- c(out, r)
  }
  out
}

score_method <- function(fit, p_true, alpha = 0.05, wt = NULL, arm = NULL) {

  # Three distinct things can go wrong, and conflating them biases the
  # summaries: a model that fits and tests cleanly but fails to predict must
  # still contribute to the rejection rate.
  fit_ok <- isTRUE(fit$fit_ok)
  # A prediction is only a prediction if it is a valid probability matrix of
  # the right shape and labeling; see valid_prob_matrix() in
  # aux_functions/align_prob.R.
  pred_ok <- valid_prob_matrix(fit$p_hat, p_true)

  # PRIMARY test: whatever the method wrapper puts in stat / df / p_value,
  # labeled by `test` ("lrt" for po, mr, tsco_*; "score" for cppo). The label
  # travels with every row so that no summary can pool test types unknowingly.
  p_value <- as.numeric(fit$p_value)
  test_ok <- is.finite(p_value)
  test <- if (is.null(fit$test)) "lrt" else as.character(fit$test)

  # ALTERNATIVE test, where a wrapper supplies one (cppo: the constrained-ML LRT
  # with chi-square_2 calibration, as a sensitivity analysis). NA otherwise.
  p_value_alt <- if (is.null(fit$p_value_alt)) NA_real_ else as.numeric(fit$p_value_alt)
  test_ok_alt <- is.finite(p_value_alt)
  test_alt <- if (is.null(fit$test_alt)) NA_character_ else as.character(fit$test_alt)

  out <- tibble(
    fit_ok = fit_ok,
    test_ok = test_ok,
    pred_ok = pred_ok,
    test = test,
    p_value = p_value,
    df = as.numeric(fit$df),
    stat = as.numeric(fit$stat),
    reject = test_ok && p_value < alpha,
    test_alt = test_alt,
    p_value_alt = p_value_alt,
    df_alt = if (is.null(fit$df_alt)) NA_real_ else as.numeric(fit$df_alt),
    stat_alt = if (is.null(fit$stat_alt)) NA_real_ else as.numeric(fit$stat_alt),
    test_ok_alt = test_ok_alt,
    reject_alt = test_ok_alt && p_value_alt < alpha,
    brier = if (pred_ok) prob_brier(fit$p_hat, p_true, wt) else NA_real_,
    rps = if (pred_ok) prob_rps(fit$p_hat, p_true, wt) else NA_real_,
    mae = if (pred_ok) prob_mae(fit$p_hat, p_true, wt) else NA_real_,
    # T_n(M) of the manuscript: the total divergence E_X KL(pi(X) || p_hat(X)),
    # which process_main_results.R splits as approx_div + est_div. It IS a KL
    # divergence (between the true and fitted joint laws, which share F_X);
    # the estimation part is not.
    total_div = if (pred_ok) prob_kl(fit$p_hat, p_true, wt) else NA_real_,
    n_warnings = length(fit$warnings),
    warnings = paste(unique(fit$warnings), collapse = " | "),
    # Optional fields. `boundary` is TRUE when the constrained MLE sits on the
    # boundary of the model's parameter space, where the chi-square reference
    # for the LRT is not justified; NA for methods that do not report it. It is
    # a diagnostic flag for a decomposition of the LRT (alt) rejection rate,
    # NOT a filter on it -- see the policy note in methods/cppo.R. `engine`
    # records which fitter produced the full fit.
    boundary = if (is.null(fit$boundary)) NA else isTRUE(fit$boundary),
    # Distance to the boundary on the log-odds scale (0 = on it), so that the
    # processor can classify at any threshold rather than one hidden cutoff.
    slack_min = if (is.null(fit$slack_min)) NA_real_ else as.numeric(fit$slack_min),
    engine = if (is.null(fit$engine)) NA_character_ else as.character(fit$engine),
    pred_engine = if (is.null(fit$pred_engine)) NA_character_ else as.character(fit$pred_engine),
    # Zero mass (aux_functions/zero_mass.R): TRUE when the class's own MLE puts
    # exactly zero probability on some (arm, category) cell with positive true
    # probability, so that total_div is Inf by construction rather than by a stopping
    # rule. `min_train_prob` is the empirical backstop.
    zero_mass = if (is.null(fit$zero_mass)) NA else isTRUE(fit$zero_mass),
    n_zero_mass_cells = if (is.null(fit$n_zero_mass_cells)) NA_integer_ else as.integer(fit$n_zero_mass_cells),
    min_train_prob = if (is.null(fit$min_train_prob)) NA_real_ else as.numeric(fit$min_train_prob),
    # Score-test diagnostics: smallest eigenvalue and condition number of the
    # efficient information, condition number of the nuisance block, and the
    # per-observation nuisance score (should be ~0 at an interior reduced fit).
    score_min_eig_eff = if (is.null(fit$score_min_eig_eff)) NA_real_ else as.numeric(fit$score_min_eig_eff),
    score_cond_eff = if (is.null(fit$score_cond_eff)) NA_real_ else as.numeric(fit$score_cond_eff),
    score_cond_nuis = if (is.null(fit$score_cond_nuis)) NA_real_ else as.numeric(fit$score_cond_nuis),
    score_nuis_per_n = if (is.null(fit$score_nuis_per_n)) NA_real_ else as.numeric(fit$score_nuis_per_n)
  )

  # Marginal risks by arm and category (see marginal_risks() above): 12
  # columns risk_hat_* from the fit and 12 columns risk_true_* from the truth.
  # NA when the fit did not predict or no arm indicator was supplied.
  if (!is.null(arm)) {
    r_true <- marginal_risks(p_true, wt, arm)
    r_hat <- if (pred_ok) marginal_risks(fit$p_hat, wt, arm) else setNames(rep(NA_real_, length(r_true)), names(r_true))
    out <- bind_cols(out,
                     as_tibble(as.list(setNames(r_hat, paste0("risk_hat_", names(r_hat))))),
                     as_tibble(as.list(setNames(r_true, paste0("risk_true_", names(r_true))))))
  }
  out
}

# Returned by a methods/*.R function when the model could not be fit at all.
# `warnings` should say why: the wrappers pass through the messages collected
# by safe_fit(), which include the error text of a failed call.
null_fit <- function(warnings = character()) {
  list(
    fit_ok = FALSE,
    p_hat = NA,
    stat = NA_real_,
    df = NA_real_,
    p_value = NA_real_,
    warnings = warnings
  )
}
