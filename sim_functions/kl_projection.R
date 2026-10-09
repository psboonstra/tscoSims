# Population KL projections: A(M) = min_theta E_X[ KL( p(.|X) || q_theta(.|X) ) ]
#
# WHAT THIS IS FOR
# ----------------
# The headline object of the study is a regret matrix. For a model class M
# fitted at sample size n,
#
#     T_n(M) = E_X[ KL( p(.|X) || q_thetahat_n(.|X) ) ]        (what we measure)
#     A(M)   = min_theta E_X[ KL( p(.|X) || q_theta(.|X) ) ]   (what this file computes)
#     E_n(M) = T_n(M) - A(M)                                    (the residual)
#
# A(M) is the APPROXIMATION error: the price of using class M at all, which no
# amount of data removes. E_n is the ESTIMATION error: the price of having only
# n observations, which vanishes as n grows. Splitting the regret this way is
# what lets the manuscript say "TsCO's approximation error under a PO truth is
# negligible" as a statement about the model class rather than about one sample
# size.
#
# E_n is defined operationally as the residual T_n - A. That makes it exact by
# construction and non-negative in every replicate, because A is the minimum of
# the same risk functional over the same class. It is deliberately NOT defined
# as E_X[KL(q_theta* || q_thetahat)]: that Pythagorean identity holds exactly
# only for linear exponential families, and cumulative logit models are curved
# families. Checked numerically: the gap is ~1e-9 for MR (which is exact) but
# 1e-3 to 5e-3 with varying sign for PO.
#
# HOW A(M) IS COMPUTED
# --------------------
# Not by fitting to a huge simulated sample. That would put estimation error
# back into the quantity whose whole purpose is to exclude it, and the error
# would be O(1/n) in exactly the regime where A(M) is itself small.
#
# Instead, exactly. Write the objective out:
#
#     E_X[KL(p||q_theta)] = E_X[ sum_k p_k(X) log p_k(X) ]      (no theta in it)
#                         - E_X[ sum_k p_k(X) log q_k(X;theta) ]
#
# The first term does not involve theta, so minimizing KL is the same as
# maximizing the second term, the POPULATION expected log-likelihood. And the
# second term is a weighted multinomial log-likelihood: if we lay out one row
# per (covariate value, outcome category) and attach the prior weight
#
#     wt = Pr(A = a) * (quadrature weight for w) * p_k(a, w)
#
# then a standard weighted fit maximizes precisely E_X[sum_k p_k log q_k].
#
# So theta* is obtained by handing that weighted pseudo-dataset to the SAME
# fitter the method itself uses -- VGAM for PO/MR/CPPO, tsco::tsco for TsCO,
# all of which accept non-integer prior weights. Nothing about the model class
# is re-derived here, so the projection is onto the class the method actually
# fits rather than onto our reading of it -- with one caveat: for CPPO the VGAM
# specification does not enforce the class's own inequality constraint, so
# kl_fit_cppo() additionally asserts that the population fit is valid and
# interior (it is, for every scenario here). (Both fitters are scale-invariant
# in the weights, verified to 8e-16, so the weights need not be counts of
# anything.)
#
# X = (A, W) with A ~ Bernoulli(1/2) and W ~ N(0, 1), so the expectation over X
# is a two-point sum times a Gauss-Hermite rule in W. Gauss-Hermite with m
# nodes integrates polynomials of degree 2m-1 exactly; the integrand here is
# smooth and bounded, and convergence in m is checked in
# verification/r_kl_projection_check.R.
#
# THE SCORING TRAP
# ----------------
# The MLE targets the KL projection, so A must be defined in KL if E_n is to be
# non-negative. If the headline accuracy comparison is run in RPS, the matching
# baseline is the RPS risk EVALUATED AT theta*, not the minimum of RPS over the
# class. Minimizing RPS over the class would give a smaller number, and
# T_n - A_RPS would then converge to a positive constant instead of zero.
# `kl_projection()` therefore returns `rps` and `brier` alongside `kl`, all
# evaluated at the same theta*.

# REQUIRES sim_functions/score_method.R to be sourced first: the risk
# functionals below delegate to prob_kl() / prob_rps() / prob_brier() there.

## ---------------------------------------------------------------------------
## Quadrature
## ---------------------------------------------------------------------------

# Gauss-Hermite nodes and weights for E[f(Z)], Z ~ N(0, 1), by Golub-Welsch.
#
# The Hermite polynomials orthonormal with respect to the standard normal
# density satisfy x He_n(x) = sqrt(n+1) He_{n+1}(x) + sqrt(n) He_{n-1}(x), so
# the Jacobi matrix is symmetric tridiagonal with zero diagonal and
# sqrt(1:(m-1)) off the diagonal. Its eigenvalues are the nodes and the squared
# first components of its eigenvectors are the weights, which sum to 1.
gauss_hermite_normal <- function(m) {
  if (m == 1L) return(list(nodes = 0, weights = 1))
  off <- sqrt(seq_len(m - 1L))
  J <- matrix(0, m, m)
  J[cbind(seq_len(m - 1L), 2:m)] <- off
  J[cbind(2:m, seq_len(m - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  ord <- order(e$values)
  list(nodes = e$values[ord], weights = (e$vectors[1, ord])^2)
}

# The quadrature grid in X = (A, W): every (a, w) pair with its probability
# mass. `wt` sums to 1, so sums against it are expectations.
kl_quad_grid <- function(n_nodes = 40L, p_treat = 0.5) {
  gh <- gauss_hermite_normal(n_nodes)
  expand <- expand.grid(node = seq_along(gh$nodes), A = c(0, 1))
  data.frame(
    A = expand$A,
    W = gh$nodes[expand$node],
    wt = gh$weights[expand$node] * ifelse(expand$A == 1, p_treat, 1 - p_treat)
  )
}


## ---------------------------------------------------------------------------
## Risk functionals, all as expectations over the grid
## ---------------------------------------------------------------------------

# These are the SAME functionals score_method.R reports, taken against the
# grid's probability masses instead of averaged over test rows. They are thin
# wrappers precisely so the formulas exist in one place: if prob_rps() ever
# changes, rps_at_projection changes with it, and the regret stays a difference of two
# things computed the same way. Note the argument order flips -- score_method's
# functions take (p_hat, p_true), these take (p, q) to read like KL(p||q).
expected_kl <- function(p, q, wt) prob_kl(q, p, wt)

expected_rps <- function(p, q, wt) prob_rps(q, p, wt)

expected_brier <- function(p, q, wt) prob_brier(q, p, wt)


## ---------------------------------------------------------------------------
## The weighted pseudo-dataset
## ---------------------------------------------------------------------------

# One row per (grid point, outcome category), with weight
# Pr(A) * quad weight * p_k. Rows with zero weight are dropped: they contribute
# nothing to the objective and some fitters dislike them.
kl_pseudo_data <- function(grid, p_true, levels_y, tol = 0) {
  K <- length(levels_y)
  n <- nrow(grid)
  out <- data.frame(
    A = rep(grid$A, times = K),
    W = rep(grid$W, times = K),
    Y = factor(rep(levels_y, each = n), levels = levels_y),
    wt = as.vector(grid$wt * as.matrix(p_true))
  )
  out[out$wt > tol, , drop = FALSE]
}


## ---------------------------------------------------------------------------
## Projection fitters
##
## Each entry must mirror the `fit_full` call in the corresponding methods/*.R
## EXACTLY -- same family, same constraints, same engine -- or A(M) would be the
## projection onto a different class than the method fits. That correspondence
## is not enforced by the code, so it is tested directly: given an unweighted
## dataset, each fitter here must return the same coefficients as the method's
## own fit. See `kl_check_fitters_match()` below.
## ---------------------------------------------------------------------------

kl_fit_po <- function(pseudo, levels_y) {
  # cumulative() warns unless the response is an ordered factor, and
  # multinomial() warns if it is, so the conversion is local to the
  # cumulative-link fitters. The level order is what the fit uses either way.
  pseudo$Y <- factor(pseudo$Y, levels = levels_y, ordered = TRUE)
  fit <- VGAM::vglm(
    Y ~ A + W, data = pseudo, weights = pseudo$wt,
    family = VGAM::cumulative(link = "logitlink", parallel = TRUE, reverse = FALSE)
  )
  list(fit = fit, predict = function(nd)
    align_prob(VGAM::predictvglm(fit, newdata = nd, type = "response"), levels_y))
}

kl_fit_mr <- function(pseudo, levels_y) {
  fit <- VGAM::vglm(
    Y ~ A + W, data = pseudo, weights = pseudo$wt,
    family = VGAM::multinomial(refLevel = 1)
  )
  list(fit = fit, predict = function(nd)
    align_prob(VGAM::predictvglm(fit, newdata = nd, type = "response"), levels_y))
}

# CPPO is the one class whose VGAM specification does not enforce its own
# parameter space: `constraints` fixes a linear span, and the ordering
# inequality gamma >= alpha_{K-2} - alpha_{K-1} is not expressible there (see
# methods/cppo.R). fxn_cppo() checks validity and falls back to a constrained
# fitter; a projection that skipped that check could return A(M) for a point
# OUTSIDE the class. So the same validity test is applied here, and
# additionally the projection must be INTERIOR -- a population pseudo-fit on
# the boundary would mean the class's best approximation is a limit point, and
# A(M) would then be an infimum the constrained fitter must compute rather
# than a VGAM optimum.
#
# For the six scenarios of this study at 40 nodes every projection is valid
# and interior; the tightest case is `cppo_alt`, whose b2 = -0.1 sits 0.02
# inside the admissibility bound of about -0.12 on the exposed face. The
# assertion below makes that a standing check rather than a one-off.
kl_fit_cppo <- function(pseudo, levels_y, G = cppo_G(levels_y), min_slack = 1e-3) {
  pseudo$Y <- factor(pseudo$Y, levels = levels_y, ordered = TRUE)   # see kl_fit_po
  fit <- VGAM::vglm(
    Y ~ A + W, data = pseudo, weights = pseudo$wt,
    family = VGAM::cumulative(link = "logitlink", parallel = FALSE, reverse = FALSE),
    constraints = cppo_constraints(levels_y, G, with_A = TRUE)
  )

  if (!cppo_vglm_valid(fit)) {
    stop("kl_fit_cppo: the VGAM population projection is not a valid CPPO fit; ",
         "A(M) must be computed with the constrained fitter instead.")
  }
  slack <- cppo_vglm_slack(fit, with_A = TRUE)
  if (!all(is.finite(slack)) || any(slack < min_slack)) {
    stop(sprintf(
      "kl_fit_cppo: population projection is on or beyond the CPPO boundary (slack unexposed %.3g, exposed %.3g); A(M) is an infimum here and needs the constrained fitter.",
      slack[["unexposed"]], slack[["exposed"]]))
  }

  list(fit = fit, predict = function(nd)
    align_prob(VGAM::predictvglm(fit, newdata = nd, type = "response"), levels_y))
}

kl_fit_tsco <- function(pseudo, levels_y, cutoff_level, stage2) {
  fit <- tsco::tsco(
    Y ~ A + W, data = pseudo, levels = levels_y, cutoff_level = cutoff_level,
    stage1 = "po", stage2 = stage2, weights = pseudo$wt, warn_degenerate = FALSE
  )
  list(fit = fit, predict = function(nd)
    align_prob(predict(fit, newdata = nd, type = "prob"), levels_y))
}

# The projection classes, keyed by the same names build_method_list() in
# sim_functions/method_setup.R uses, so that a (scenario, method) pair in the
# scores table can be joined to its A(M). `cutoff_level2` adds the entries for
# the TsCO methods fitted at the second cutoff; it may be omitted when only
# the cutoff_level methods are wanted.
kl_fitters <- function(levels_y, cutoff_level, cutoff_level2 = NULL) {
  force(levels_y); force(cutoff_level); force(cutoff_level2)
  out <- list(
    po        = function(pseudo) kl_fit_po(pseudo, levels_y),
    mr        = function(pseudo) kl_fit_mr(pseudo, levels_y),
    cppo      = function(pseudo) kl_fit_cppo(pseudo, levels_y),
    tsco_popo = function(pseudo) kl_fit_tsco(pseudo, levels_y, cutoff_level, "po"),
    tsco_pomr = function(pseudo) kl_fit_tsco(pseudo, levels_y, cutoff_level, "multinomial")
  )
  if (!is.null(cutoff_level2)) {
    out$tsco_popo2 <- function(pseudo) kl_fit_tsco(pseudo, levels_y, cutoff_level2, "po")
    out$tsco_pomr2 <- function(pseudo) kl_fit_tsco(pseudo, levels_y, cutoff_level2, "multinomial")
  }
  out
}


## ---------------------------------------------------------------------------
## The projection itself
## ---------------------------------------------------------------------------

# A(M) for one (scenario, method) pair.
#
# `cutoff_level` is the cutoff of the TsCO data-generating mechanisms AND of
# the tsco_popo / tsco_pomr classes; `cutoff_level2` is the cutoff of the
# tsco_popo2 / tsco_pomr2 classes (see sim_functions/method_setup.R).
#
# Returns the three risks at theta* -- `kl` is A(M); `rps` and `brier` are the
# baselines to subtract when the headline comparison is run in those scores,
# evaluated AT theta* rather than minimized in their own right (see the scoring
# trap above). `q_star` is the projected distribution on the grid, kept so that
# callers can inspect where the class fails rather than only by how much.
# `p_true_fn` overrides the scenario lookup: a function of the grid returning an
# n_grid x K matrix, for parameter settings that are not named scenarios.
kl_projection <- function(scenario, method, levels_y, cutoff_level = "5",
                          n_nodes = 40L, fitters = NULL, p_true_fn = NULL,
                          cutoff_level2 = NULL) {

  grid <- kl_quad_grid(n_nodes)
  p_true <- if (is.null(p_true_fn)) {
    true_prob_scenario(grid, scenario, cutoff_level = cutoff_level)
  } else {
    p_true_fn(grid)
  }
  pseudo <- kl_pseudo_data(grid, p_true, levels_y)

  if (is.null(fitters)) fitters <- kl_fitters(levels_y, cutoff_level, cutoff_level2)
  if (!method %in% names(fitters)) stop("No projection fitter for method: ", method)

  # The outer Gauss-Hermite nodes carry weights down to 1e-30, so VGAM floors
  # the working weights of those pseudo-rows and warns once per IRLS step.
  # The floor changes the step, not the fixed point (the score is unaffected):
  # refitting without the sub-1e-12 rows moves the coefficients by ~1e-10.
  # Only that warning is muffled; anything else still surfaces.
  f <- withCallingHandlers(
    fitters[[method]](pseudo),
    warning = function(w) {
      if (grepl("working weights variable 'wz' have been replaced", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning")
    }
  )
  q_star <- f$predict(grid[, c("A", "W")])

  list(
    scenario = scenario, method = method, n_nodes = n_nodes,
    kl    = expected_kl(p_true, q_star, grid$wt),
    rps   = expected_rps(p_true, q_star, grid$wt),
    brier = expected_brier(p_true, q_star, grid$wt),
    theta = tryCatch(stats::coef(f$fit), error = function(e) NA),
    q_star = q_star, p_true = p_true, grid = grid
  )
}

# The whole approximation-error table: one row per (scenario, method).
kl_projection_table <- function(scenarios, methods, levels_y, cutoff_level = "5",
                                n_nodes = 40L, verbose = TRUE, cutoff_level2 = NULL) {
  fitters <- kl_fitters(levels_y, cutoff_level, cutoff_level2)
  rows <- list()
  for (s in scenarios) for (m in methods) {
    r <- tryCatch(
      kl_projection(s, m, levels_y, cutoff_level, n_nodes, fitters),
      error = function(e) list(kl = NA_real_, rps = NA_real_, brier = NA_real_,
                               err = conditionMessage(e))
    )
    if (verbose) cat(sprintf("  %-16s %-10s approx_div = %.6e%s\n", s, m, r$kl,
                             if (!is.null(r$err)) paste("   ERROR:", r$err) else ""))
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = s, method = m, n_nodes = n_nodes,
      approx_div = r$kl, rps_at_projection = r$rps, brier_at_projection = r$brier,
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}


## ---------------------------------------------------------------------------
## Regret
## ---------------------------------------------------------------------------

# T_n - A for one replicate's fitted probabilities. `p_hat` and `p_true` are on
# whatever evaluation set the simulation used, so T_n carries Monte Carlo error
# from that set while A does not; use a large test set or the grid itself.
#
# Non-negativity of E_n depends on HOW T_n is evaluated. With the deterministic
# quadrature grid (eval_by = "grid", the pipeline default) A and T_n are the
# same functional on the same grid and every accepted fit lies in the class, so
# E_n >= 0 holds EXACTLY for every replicate -- process_main_results.R treats a
# negative value as a validation failure. With a random Monte Carlo test set
# (eval_by = "mc", wt = NULL) T_n carries sampling error that A does not, and a
# lucky draw can put T_n a little below A. This helper supports both; the
# non-negativity guarantee belongs to the first.
#
# WHAT E_n IS (and is not). Writing p for the truth, p* for the projection
# and p_hat for the fit,
#
#   E_n = T_n - A = E_X sum_k p_k log(p*_k / p_hat_k),
#
# the excess risk of p_hat over the best-in-class p* under the TRUE data
# distribution: an estimation-regret term, weighted by p. It is NOT in general
# the KL divergence KL(p* || p_hat) = E_X sum_k p*_k log(p*_k / p_hat_k), which
# is weighted by p*. The difference E_X sum_k (p_k - p*_k) log(p*_k / p_hat_k)
# vanishes at first order in (theta_hat - theta*) for any smooth class (the
# p-weighted piece by the projection's stationarity, the p*-weighted piece
# because sum_k d p*_k = 0), but at second order it is
# (1/2) delta' (H - I*) delta, where H = -E_X sum_k p_k d^2 log p*_k is the
# Hessian in the n E_n -> (1/2) Z' H Z limit and I* is the Fisher information
# of the class at theta* as if the class were true. So the two agree exactly
# when
#   (a) the class contains the truth (p = p*, A = 0, E_n = T_n = KL(p || p_hat)),
#   (b) the class is a canonical exponential family, as `mr` is: log(p*/p_hat)
#       is then linear in the sufficient statistics plus a y-free term, the
#       projection's first-order condition is exact moment matching, and the
#       Pythagorean identity KL(p||p_hat) = KL(p||p*) + KL(p*||p_hat) holds on
#       the same grid the projection was computed on;
# and differ at the same O_p(1/n) order as E_n itself for the curved classes
# (po, cppo, tsco_*) under misspecification, with H - I* of no fixed sign. Do
# not describe E_n as "the KL divergence between the fit and the projection"
# except for `mr`. Its non-negativity comes from p* minimizing E_p[-log q]
# over the class, not from being a divergence between p_hat and p*.
kl_regret <- function(p_hat, p_true, approx_div, wt = NULL) {
  if (is.null(wt)) wt <- rep(1 / nrow(as.matrix(p_true)), nrow(as.matrix(p_true)))
  total_div <- expected_kl(p_true, p_hat, wt)
  c(total_div = total_div, approx_div = approx_div, est_div = total_div - approx_div)
}
