# Constrained partial proportional odds (Peterson and Harrell, 1990). The A
# effect is allowed to depart from proportionality at the highest cutpoint
# only, through the prespecified contrast G -- the manuscript's ECMO form,
#   Pr(Y >= k | Z) = expit(a_k - z b1 - z 1[k = K-1] b2).
#
# G is derived from `levels_y` via cppo_G() (defined in
# sim_functions/true_probs.R) rather than hard-coded, so that changing the
# number of outcome levels cannot leave a wrong-length G behind. The fitted
# contrast deliberately matches the one the CPPO data-generating mechanism
# uses, so that `cppo_alt` is a scenario where this method is correctly
# specified.
#
# WHAT fxn_cppo RETURNS
# ---------------------
# Two tests of the A effect, and predicted probabilities:
#
#   PRIMARY (stat / df / p_value, test = "score")
#       the efficient Rao score test of H0: b1 = b2 = 0, evaluated at the
#       reduced fit (PO in W alone). See the score-test section below.
#   SENSITIVITY (stat_alt / df_alt / p_value_alt, test_alt = "lrt")
#       the 2-df likelihood-ratio test of the same hypothesis, comparing the
#       constrained-ML CPPO fit with the reduced fit and referred to
#       chi-square_2.
#   p_hat
#       predicted category probabilities from the full CPPO fit, pushed to
#       the exact zero-mass limit where the class's MLE demands it
#       (aux_functions/zero_mass.R).
#
# VALIDITY OF THE FIT
# -------------------
# A CPPO fit is only meaningful inside the CPPO parameter space, i.e. where the
# fitted cumulative probabilities stay ordered for every row. With the
# departure at the last cutpoint that is a single inequality for the exposed
# rows,
#     gamma >= alpha_{K-2} - alpha_{K-1}        (on VGAM's Pr(Y <= j) scale)
# and nothing in VGAM enforces it: the `constraints` argument fixes the LINEAR
# span of the coefficients and cannot express an inequality; the IRLS objective
# sums log mu[i, y_i] over OBSERVED cells only, so a negative fitted probability
# in an EMPTY cell never enters the likelihood; and half-stepping does not help
# because the likelihood goes UP as the fit leaves the space -- assigning
# negative mass to an unoccupied cell frees mass for the occupied ones.
#
# This matters in practice. The cell that governs it is the second-highest
# category, which has baseline probability 0.03 and is empty in the exposed arm
# in about 6% of n = 200 null datasets. On such a dataset an unconstrained
# fitter runs gamma to -infinity and reports an LRT in the hundreds against a
# null exposure, where the constrained answer is a few units; left unchecked
# that roughly doubles the apparent type I error (see verification/
# FINDINGS.md).
#
# So `fxn_cppo` (1) fits with VGAM, (2) checks the fitted probabilities on the
# training data for validity and the fit for convergence, and (3) if either
# fails, refits BOTH models by direct maximum likelihood with the parameter
# space enforced as box constraints on the cutpoint spacings and on the
# exposed-arm slack (see the direct-fitter section below). A tag is appended
# to `warnings` whenever this happens. `engine = "direct"` skips VGAM and
# always uses the constrained fit.
#
# EVALUATION POLICY FOR THE BOUNDARY
# ----------------------------------
# A fit whose constrained MLE sits ON the boundary -- an empty departure cell
# in the exposed arm, or an empty outcome level -- is a valid fit with valid
# predictions. What is not justified there is the chi-square_2 reference for
# the LRT. In this design the boundary is common: about two thirds of
# `cppo_alt` draws at n = 200 have an empty exposed-arm departure cell.
#
# That is why the score test is the primary result. It is evaluated at the
# reduced fit, which is always interior, so it does not inherit the boundary
# problem. The LRT is retained as the sensitivity analysis: the harness records
# the boundary event in `boundary` and the distance to it in `slack_min`, and
# returns the chi-square_2 p-value regardless, so the LRT's rejection rate is
# the unconditional operating characteristic of a defined procedure --
# CONSTRAINED-ML CPPO WITH THE 2-DF LRT OF b1 = b2 = 0 AND chi-square_2
# CALIBRATION -- with the boundary rate and the rejection rate among interior
# fits reported alongside (process_main_results.R). Boundary replicates are
# never dropped: the event is a function of the outcome and, under `cppo_alt`,
# of the very effect under test, so conditioning on it would bias the
# comparison.
#
# Neither test is "CPPO as practiced". Peterson and Harrell (1990, Section
# 3.2) test the association of a constrained variable with the response by a
# TWO-DF WALD TEST of beta = 0, gamma = 0 -- the test most exposed to a
# boundary MLE, since it needs the information matrix there. Their Section 3.1
# score tests are for the proportional-odds hypothesis (gamma = 0), not for
# association. Standard VGAM usage does not enforce the parameter space, and
# the constrained fitter below is this study's own. (Their "constrained" is
# the linear constraint on the PPO deviation that defines CPPO; the inequality
# constraint on the parameter space is a separate thing and the manuscript
# must not conflate the two.)
#
# A fit that did NOT converge is a different matter: it is a failure of the
# fitter, not a property of the model, and is returned as fit_ok = FALSE.

cppo_constraints <- function(levels_y, G = cppo_G(levels_y), with_A = TRUE) {
  M <- length(levels_y) - 1L

  if (with_A && length(G) != M) {
    stop("G must have length K - 1.")
  }

  if (with_A) {
    list(
      "(Intercept)" = diag(M),
      A = cbind(common = rep(1, M), deviation = G),
      W = matrix(1, nrow = M, ncol = 1)
    )
  } else {
    list(
      "(Intercept)" = diag(M),
      W = matrix(1, nrow = M, ncol = 1)
    )
  }
}


## ---------------------------------------------------------------------------
## Distance to the boundary of the CPPO parameter space
##
## Two separate questions get two separate functions:
##
##   cppo_vglm_slack()  how far the fit is from the boundary. A property of the
##                      model, measured on the log-odds scale, with one value
##                      per arm because each arm has its own face.
##   cppo_vglm_valid()  whether VGAM returned something numerically usable.
##
## A fit can sit exactly ON the boundary and still be perfectly valid
## numerically -- that is the common case -- so the second question does not
## answer the first, and conflating them would hide the boundary.
## ---------------------------------------------------------------------------

# Slack in the ordering constraints, from the linear predictors at W = 0.
#
# With eta_j = b0_j + A (b_common + G_j b_dev) + W b_W, both the W term and the
# common A effect are parallel across j and therefore cancel out of every
# consecutive difference. So admissibility is two conditions on the cutpoint
# spacings alone, one per arm, and W = 0 is without loss of generality:
#
#   unexposed rows:  diff(eta_j | A = 0) >= 0
#   exposed rows:    diff(eta_j | A = 1) >= 0
#
# Reading them off `predictvglm` rather than off `coef()` keeps this
# independent of VGAM's naming of constrained coefficients and correct for any
# G, not just the last-cutpoint indicator. The returned values are distances on
# the log-odds scale; negative means the fit has left the space.
cppo_vglm_slack <- function(fit, with_A = TRUE) {
  nd <- if (with_A) data.frame(A = c(0, 1), W = 0) else data.frame(W = 0)

  eta <- tryCatch(
    VGAM::predictvglm(fit, newdata = nd, type = "link"),
    error = function(e) NULL
  )
  if (is.null(eta) || !is.matrix(eta) || ncol(eta) < 2L || !all(is.finite(eta))) {
    return(c(unexposed = NA_real_, exposed = NA_real_))
  }

  gaps <- function(row) min(diff(eta[row, ]))
  if (with_A) {
    c(unexposed = gaps(1L), exposed = gaps(2L))
  } else {
    c(unexposed = gaps(1L), exposed = gaps(1L))
  }
}

# Which faces are active, as tags. `eps` is a log-odds distance; the two
# regimes are separated by nearly two orders of magnitude in practice (a
# well-behaved fit has slack above 0.03, a boundary fit below 1e-7 at n = 200),
# so the threshold is not delicate.
cppo_boundary_tags <- function(slack, eps = 1e-3) {
  tags <- character()
  if (isTRUE(slack[["unexposed"]] < eps)) {
    tags <- c(tags, "cppo: at the boundary -- cutpoint spacing (unexposed arm)")
  }
  if (isTRUE(slack[["exposed"]] < eps)) {
    tags <- c(tags, "cppo: at the boundary -- deviation parameter (exposed arm)")
  }
  tags
}


## ---------------------------------------------------------------------------
## Numerical validity of a VGAM fit
## ---------------------------------------------------------------------------

# TRUE iff every fitted category probability on the training data is finite
# and non-negative (i.e. the cumulative probabilities are ordered for every
# row) and the iterations did not hit the ceiling. Any failure means the
# reported log-likelihood is not the value of the CPPO likelihood at an
# admissible parameter and must not be used in a likelihood-ratio test.
cppo_vglm_valid <- function(fit, tol = 1e-10) {
  mu <- tryCatch(fit@fitted.values, error = function(e) NULL)
  if (is.null(mu)) {
    mu <- tryCatch(VGAM::fitted(fit), error = function(e) NULL)
  }
  if (is.null(mu) || !all(is.finite(mu)) || any(mu < -tol)) {
    return(FALSE)
  }

  converged <- tryCatch(
    is.null(fit@control$maxit) || fit@iter < fit@control$maxit,
    error = function(e) TRUE
  )

  # A fit that overshoots the boundary reports criterion["loglikelihood"] as
  # NaN, which vglm_lrt() turns into an NA statistic. Left unchecked that makes
  # the replicate silently untestable rather than refit.
  usable_loglik <- is.finite(vglm_loglik(fit))

  isTRUE(converged) && usable_loglik
}


## ---------------------------------------------------------------------------
## Direct maximum likelihood with the parameter space enforced
##
## Everything here is on the manuscript's scale, Pr(Y >= k) = expit(alpha_k -
## eta), with alpha decreasing. Only the log-likelihood and the fitted
## probabilities are used downstream, both of which are invariant to the
## choice of scale, so this need not match VGAM's coefficient convention.
##
## PARAMETERIZATION
## ----------------
## The admissible region is a set of non-negativity constraints:
##
##     s_j = alpha_{j-1} - alpha_j  >= 0     j = 2..M     cutpoint spacings
##     u   = gamma + s_M            >= 0                  exposed-arm face
##
## (u >= 0 is gamma >= alpha_M - alpha_{M-1}: the exposed rows' last two
## cumulative probabilities may not cross. With G the last-cutpoint indicator
## it is the only inequality gamma introduces.)
##
## The raw s_j and u are the parameters, with lower bounds of zero handled by
## L-BFGS-B. This is chosen over a log transform (s_j = exp(d_j)) because the
## boundary must be ATTAINABLE: an empty outcome category has its MLE at
## s_j = 0 exactly, which exp() can only approach, so under a log transform
## the supremum has no finite optimizer and the reported optimum, likelihood
## and LRT would depend on stopping tolerances -- precisely in the sparse
## regime this fitter exists for. With box constraints "on the boundary" means
## "a bound is active", read off exactly rather than through a threshold, and
## a convergence code refers to a point that exists.
##
## Layout of the parameter vector v, shared by both models:
##
##     v[1]              alpha_1                      free
##     v[2..M]           s_2..s_M                     >= 0
##     v[M+1 .. M+p]     beta                         free
##     v[M+p+1]          u                            >= 0    (full model only)
##
## CONVERGENCE
## -----------
## optim's convergence flag is necessary, not sufficient. Each fit is also
## checked against the Karush-Kuhn-Tucker conditions at the returned point:
## the gradient of the negative log-likelihood must vanish in every free
## coordinate and be non-negative in every coordinate sitting at its lower
## bound (moving into the feasible region must not improve the objective).
## `converged` is TRUE only if both hold. A failed fit is reported as a
## failure, not as fit_ok = TRUE with a tag.
## ---------------------------------------------------------------------------

cppo_direct_cutpoints <- function(v, M) {
  cumsum(c(v[1], -v[2:M]))
}

# n x K category probabilities from n x M upper cumulative probabilities.
cppo_direct_probs_from_q <- function(q) {
  M <- ncol(q)
  cbind(1 - q[, 1], q[, -M, drop = FALSE] - q[, -1, drop = FALSE], q[, M])
}

# Log-likelihood contribution. An empty category at an active bound has
# probability exactly zero, which never enters because no observation sits
# there; an OBSERVED category driven to zero is penalized through the floor,
# and the optimizer moves away from it.
.cppo_direct_ll <- function(pr, Yidx) {
  sum(log(pmax(pr[cbind(seq_along(Yidx), Yidx)], 1e-300)))
}

# Reduced model: PO in the non-A columns of X.
po_direct_nll <- function(v, X, Yidx, M) {
  p <- ncol(X)
  alpha <- cppo_direct_cutpoints(v, M)
  beta <- v[(M + 1):(M + p)]
  eta <- drop(X %*% beta)
  q <- plogis(outer(-eta, alpha, "+"))
  -.cppo_direct_ll(cppo_direct_probs_from_q(q), Yidx)
}

# Full model.
cppo_direct_nll <- function(v, X, Yidx, a_col, G, M) {
  p <- ncol(X)
  alpha <- cppo_direct_cutpoints(v, M)
  beta <- v[(M + 1):(M + p)]
  gamma <- v[M + p + 1] - v[M]              # u - s_M
  eta <- drop(X %*% beta)
  lin <- outer(-eta, alpha, "+") - outer(gamma * X[, a_col], G)
  pr <- cppo_direct_probs_from_q(plogis(lin))
  if (any(pr < -1e-12)) return(1e10)        # unreachable for last-cutpoint G; a guard
  -.cppo_direct_ll(pr, Yidx)
}

# Analytic gradients. With numerical gradients L-BFGS-B stops where ITS
# estimate of the gradient vanishes, which at optim's default step of 1e-3 is
# ~1e-3 away from stationarity -- enough to fail an honest KKT check while
# reporting convergence. The gradients below are exact.
#
# With category k having probability pr_k = q_{k-1} - q_k (q_0 = 1, q_K = 0),
#   d nll / d lin_{ij} = -(1 / pr_{i,y_i}) * q_ij (1 - q_ij) * (1[j = y_i - 1] - 1[j = y_i])
# and lin_ij = alpha_j - eta_i - gamma A_i G_j. `D` below is that n x M matrix.
.cppo_direct_D <- function(q, Yidx, floor = 1e-12) {
  n <- nrow(q); M <- ncol(q)
  pr <- cppo_direct_probs_from_q(q)
  py <- pmax(pr[cbind(seq_len(n), Yidx)], floor)
  D <- matrix(0, n, M)
  # j = y - 1 contributes +1; j = y contributes -1 (only where those j exist)
  has_lo <- Yidx >= 2L
  D[cbind(which(has_lo), Yidx[has_lo] - 1L)] <- 1
  has_hi <- Yidx <= M
  D[cbind(which(has_hi), Yidx[has_hi])] <- D[cbind(which(has_hi), Yidx[has_hi])] - 1
  -D * q * (1 - q) / py
}

# Chain rule from (d nll / d alpha_j) to the spacing parameterization:
# alpha_j = v_1 - sum_{l=2}^{j} v_l, so d/dv_1 = sum_j g_j and d/dv_l = -sum_{j>=l} g_j.
.cppo_direct_alpha_to_v <- function(g_alpha) {
  M <- length(g_alpha)
  c(sum(g_alpha), -rev(cumsum(rev(g_alpha)))[-1])
}

po_direct_grad <- function(v, X, Yidx, M) {
  p <- ncol(X)
  alpha <- cppo_direct_cutpoints(v, M)
  beta <- v[(M + 1):(M + p)]
  eta <- drop(X %*% beta)
  q <- plogis(outer(-eta, alpha, "+"))
  D <- .cppo_direct_D(q, Yidx)
  g_alpha <- colSums(D)
  g_beta <- -drop(crossprod(X, rowSums(D)))
  c(.cppo_direct_alpha_to_v(g_alpha), g_beta)
}

cppo_direct_grad <- function(v, X, Yidx, a_col, G, M) {
  p <- ncol(X)
  alpha <- cppo_direct_cutpoints(v, M)
  beta <- v[(M + 1):(M + p)]
  gamma <- v[M + p + 1] - v[M]
  eta <- drop(X %*% beta)
  lin <- outer(-eta, alpha, "+") - outer(gamma * X[, a_col], G)
  q <- plogis(lin)
  D <- .cppo_direct_D(q, Yidx)
  g_alpha <- colSums(D)
  g_beta <- -drop(crossprod(X, rowSums(D)))
  g_gamma <- -sum(D * outer(X[, a_col], G))
  g_v <- c(.cppo_direct_alpha_to_v(g_alpha), g_beta, g_gamma)
  g_v[M] <- g_v[M] - g_gamma               # gamma = u - s_M
  g_v
}

# Data-driven start: cutpoints from the marginal outcome distribution, with
# half an observation added to every cell so that an empty one starts inside
# the region rather than on its edge.
cppo_direct_start <- function(Yidx, K, p) {
  tab <- tabulate(Yidx, K) + 0.5
  cum <- rev(cumsum(rev(tab)))[-1] / sum(tab)
  a0 <- qlogis(cum)
  c(a0[1], pmax(-diff(a0), 1e-3), rep(0, p))
}

# Central-difference gradient, one-sided at an active lower bound so that the
# evaluation never leaves the feasible region.
.cppo_num_grad <- function(f, v, lower, h = 1e-6, ...) {
  g <- numeric(length(v))
  for (i in seq_along(v)) {
    at_bound <- is.finite(lower[i]) && v[i] <= lower[i] + h
    if (at_bound) {
      vp <- v; vp[i] <- v[i] + h
      g[i] <- (f(vp, ...) - f(v, ...)) / h
    } else {
      vp <- v; vp[i] <- v[i] + h
      vm <- v; vm[i] <- v[i] - h
      g[i] <- (f(vp, ...) - f(vm, ...)) / (2 * h)
    }
  }
  g
}

# KKT check at a returned optimum, using the analytic gradient (verified
# against finite differences in verification/r_cppo_fitter_check.R). The
# check is on the PER-OBSERVATION gradient, gradient / n, against a fixed
# tolerance: achieved residuals are ~1e-7 at n = 200 and ~2e-7 at n = 1000, so
# 1e-6 has an order of magnitude of headroom.
#
# A gradient threshold is not scale-invariant in the predictors. This one is
# calibrated to the design here -- A binary, W standard normal -- and would
# need revisiting for predictors on a very different scale.
.cppo_kkt <- function(gr, v, lower, n, tol = 1e-6, ...) {
  g <- gr(v, ...) / n
  at_bound <- is.finite(lower) & v <= lower + 1e-10
  # Free coordinates: stationarity. Bound coordinates: no feasible descent.
  viol <- ifelse(at_bound, pmax(-g, 0), abs(g))
  list(ok = all(viol <= tol), max_violation = max(viol), gradient = g,
       active = at_bound)
}

# The objective floors observed-cell probabilities at 1e-300 so that a stray
# step cannot produce log(0); that makes it differ from the exact multinomial
# log-likelihood wherever an OBSERVED cell is driven below the floor. The
# optimum must never be there. This returns the smallest probability the fit
# assigns to any observed cell; a converged fit must clear `min_obs_prob_tol`
# by a wide margin or it is not accepted as exact constrained ML.
.cppo_min_obs_prob <- function(pr, Yidx) {
  min(pr[cbind(seq_along(Yidx), Yidx)])
}
min_obs_prob_tol <- 1e-12

.cppo_lbfgsb <- function(par, fn, gr, lower, ...) {
  stats::optim(
    par, fn, gr, ..., method = "L-BFGS-B", lower = lower,
    control = list(maxit = 5000, factr = 1e2, pgtol = 1e-9)
  )
}

# Reduced (PO) model. Returned first because the full model starts from it.
po_direct_fit <- function(X, Yidx, K) {
  M <- K - 1L
  p <- ncol(X)
  lower <- c(-Inf, rep(0, M - 1L), rep(-Inf, p))

  best <- NULL
  for (s0 in list(cppo_direct_start(Yidx, K, p))) {
    o <- tryCatch(.cppo_lbfgsb(s0, po_direct_nll, po_direct_grad, lower,
                               X = X, Yidx = Yidx, M = M),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) stop("po_direct_fit: every start failed")

  kkt <- .cppo_kkt(po_direct_grad, best$par, lower, n = length(Yidx),
                   X = X, Yidx = Yidx, M = M)
  alpha <- cppo_direct_cutpoints(best$par, M)
  beta <- best$par[(M + 1):(M + p)]
  q <- plogis(outer(-drop(X %*% beta), alpha, "+"))
  min_obs_prob <- .cppo_min_obs_prob(cppo_direct_probs_from_q(q), Yidx)

  list(
    par = best$par,
    loglik = -best$value,
    alpha = alpha,
    beta = beta,
    slack_unexposed = min(best$par[2:M]),
    on_boundary = any(kkt$active),
    converged = best$convergence == 0L && kkt$ok && min_obs_prob > min_obs_prob_tol,
    optim_code = best$convergence,
    kkt_max_violation = kkt$max_violation,
    min_obs_prob = min_obs_prob
  )
}

# Full (CPPO) model.
#
# Starts: the reduced-model solution with gamma = 0, i.e. u = s_M -- the full
# nll there EQUALS the reduced nll, so any improvement the optimizer finds
# makes the LRT statistic non-negative by construction -- plus a spread of u
# values from the data-driven start. `red` may be passed in to avoid refitting.
cppo_direct_fit <- function(X, Yidx, a_col, G, K, red = NULL) {
  M <- K - 1L
  p <- ncol(X)
  lower <- c(-Inf, rep(0, M - 1L), rep(-Inf, p), 0)

  if (is.null(red)) {
    red <- po_direct_fit(X[, -a_col, drop = FALSE], Yidx, K)
  }

  # Reduced solution lifted into the full parameterization: beta_A = 0, u = s_M.
  red_par <- red$par
  beta_full <- numeric(p)
  beta_full[-a_col] <- red_par[(M + 1):(M + p - 1L)]
  start_red <- c(red_par[1:M], beta_full, red_par[M])

  s0 <- cppo_direct_start(Yidx, K, p)
  starts <- c(
    list(start_red),
    lapply(c(0, 0.5, 2), function(u0) c(s0, u0))
  )

  best <- NULL
  for (v0 in starts) {
    o <- tryCatch(
      .cppo_lbfgsb(v0, cppo_direct_nll, cppo_direct_grad, lower,
                   X = X, Yidx = Yidx, a_col = a_col, G = G, M = M),
      error = function(e) NULL
    )
    if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) stop("cppo_direct_fit: every start failed")

  kkt <- .cppo_kkt(cppo_direct_grad, best$par, lower, n = length(Yidx),
                   X = X, Yidx = Yidx, a_col = a_col, G = G, M = M)
  alpha <- cppo_direct_cutpoints(best$par, M)
  u <- best$par[M + p + 1]
  beta <- best$par[(M + 1):(M + p)]
  gamma <- u - best$par[M]
  lin <- outer(-drop(X %*% beta), alpha, "+") - outer(gamma * X[, a_col], G)
  min_obs_prob <- .cppo_min_obs_prob(cppo_direct_probs_from_q(plogis(lin)), Yidx)

  list(
    par = best$par,
    loglik = -best$value,
    alpha = alpha,
    beta = beta,
    gamma = gamma,
    # Both faces, on the log-odds scale, same convention as cppo_vglm_slack().
    # Zero means the face is active. Never negative by construction.
    slack_exposed = u,
    slack_unexposed = min(best$par[2:M]),
    # Which bounds are active, exactly.
    active_exposed = kkt$active[M + p + 1],
    active_unexposed = any(kkt$active[2:M]),
    on_boundary = any(kkt$active),
    converged = best$convergence == 0L && kkt$ok && min_obs_prob > min_obs_prob_tol,
    optim_code = best$convergence,
    kkt_max_violation = kkt$max_violation,
    min_obs_prob = min_obs_prob,
    reduced = red
  )
}

## ---------------------------------------------------------------------------
## Rao score test of H0: b1 = b2 = 0 -- CPPO's primary test
##
## WHY IT IS HERE. The LRT above compares the constrained full-model MLE with
## the reduced-model MLE, and in a sparse cell the full-model MLE sits on the
## boundary of the CPPO parameter space (about two thirds of cppo_alt draws at
## n = 200), where the chi-square_2 reference is not justified. The score test never
## computes the full-model MLE. It is evaluated at the REDUCED fit -- PO in W,
## which has no A parameters, is always interior, and is regular -- so its
## chi-square_2 null law needs nothing about the alternative's parameter space.
## Under H0 the truth is interior to the CPPO space (b2 = 0 > -s_M whenever
## every level is observed in the population), so the standard Rao argument
## goes through. The boundary problem does not arise, by construction.
##
## Peterson and Harrell (1990, Section 3.1) use Rao score tests, evaluated
## under the proportional-odds fit, for the PROPORTIONAL-ODDS hypothesis
## gamma = 0; for association they use a 2-df Wald test (Section 3.2). The test
## here applies their Section 3.1 machinery to the association hypothesis
## instead -- null model PO in W, test (b1, b2) jointly -- which is in their
## spirit but is not what they wrote for association. It is CPPO's PRIMARY
## inferential result; the LRT is the sensitivity analysis.
##
## Power is a separate matter: the b2 score is essentially the observed minus
## expected count in the departure cell of the exposed arm, and when that cell
## is empty the score is just minus a small expected count. That is an honest
## statement of how much information the data carry about b2, not a
## calibration failure.
##
## PARAMETERIZATION. The natural one, theta = (alpha_1..alpha_M, beta_W, b1,
## b2), with lin_ij = alpha_j - beta_W W_i - A_i (b1 + b2 G_j). No constraint
## transform is needed because nothing is fitted here: the null estimate is
## taken from po_direct_fit() and (b1, b2) are set to zero. The score S is the
## gradient of the log-likelihood at that point; the nuisance components are
## zero up to the reduced fit's convergence. Statistic = S' I^-1 S, referred
## to chi-square_2.
##
## EXPECTED (FISHER) INFORMATION, as in the classical Rao score statistic,
##     I = sum_i sum_k p_ik  g_ik g_ik'.
## The observed-information version (`info = "observed"`, kept only as a
## diagnostic for the verification scripts) is numerically unstable in sparse
## cells. The mechanism: the b2 score for an exposed row is +(1 - q_M) if Y is
## the top category and -q_M(1 - q_M)/p_4 if Y is the departure category (p_4
## ~ 0.03), zero otherwise, and these cancel in expectation. When the exposed
## departure cell is empty -- about one null draw in ten at n = 200 -- the
## score keeps its many small positive terms and loses its few large negative
## ones, and the observed Hessian loses the 1/p_4 term with them, so the
## observed-information statistic is enormous on every such draw. The expected
## information retains that term whether or not the cell was observed. None of
## this makes the expected-information statistic well calibrated BY ARGUMENT:
## the score is a sum of a common small term and a rare large one and is
## therefore skewed at n = 200, and Peterson and Harrell (1990, Section 7)
## report erroneous score-test behavior with empty or sparse cells and
## near-singular information. Calibration in this design is established by
## the null simulation, not by argument; verification/r_cppo_score_check.R is
## the dedicated check.
##
## THE EFFICIENT SCORE FORM. With theta = (lambda, psi), lambda the nuisance
## (cutpoints, beta_W) and psi = (b1, b2), the statistic is
##     U' I_eff^-1 U,   U = S_psi,   I_eff = I_pp - I_pl I_ll^-1 I_lp,
## the Schur complement. At the restricted MLE S_lambda = 0, so this equals
## S' I^-1 S with the full vector; the Schur form is used because it states the
## 2-df test directly, does not lean on S_lambda vanishing to numerical
## precision, and exposes I_ll and I_eff for the diagnostics below. A
## rank-deficient or numerically singular I_eff -- the sparse-data failure
## Peterson and Harrell describe -- returns NO test rather than a forced solve.
##
## REGULARITY OF THE NULL FIT. If a level is unobserved in BOTH arms the
## reduced fit itself is on the boundary (a spacing at zero) and the score is
## not zero in the nuisance directions; the test's premise fails and it is
## returned as NA with a tag. This is rare (well under 1% of null draws, a few
## percent of cppo_alt draws at n = 200) and is counted in `p_no_test`.
## ---------------------------------------------------------------------------

# Per-row gradient of the NEGATIVE log-likelihood in the natural
# parameterization: an n x p matrix whose column sums are the gradient.
.cppo_natural_grad_rows <- function(theta, X, Yidx, a_col, w_cols, G, M) {
  alpha <- theta[1:M]
  beta_w <- theta[M + seq_along(w_cols)]
  b1 <- theta[M + length(w_cols) + 1L]
  b2 <- theta[M + length(w_cols) + 2L]
  A <- X[, a_col]
  eta <- drop(X[, w_cols, drop = FALSE] %*% beta_w)
  lin <- outer(-eta, alpha, "+") - outer(A, b1 + b2 * G)
  q <- plogis(lin)
  D <- .cppo_direct_D(q, Yidx)              # d nll_i / d lin_ij
  rs <- rowSums(D)
  cbind(D,
        -X[, w_cols, drop = FALSE] * rs,
        -A * rs,
        -A * drop(D %*% G))
}

.cppo_natural_grad <- function(theta, X, Yidx, a_col, w_cols, G, M) {
  colSums(.cppo_natural_grad_rows(theta, X, Yidx, a_col, w_cols, G, M))
}

# Category probabilities at theta, n x K.
.cppo_natural_probs <- function(theta, X, a_col, w_cols, G, M) {
  alpha <- theta[1:M]
  beta_w <- theta[M + seq_along(w_cols)]
  b1 <- theta[M + length(w_cols) + 1L]
  b2 <- theta[M + length(w_cols) + 2L]
  eta <- drop(X[, w_cols, drop = FALSE] %*% beta_w)
  lin <- outer(-eta, alpha, "+") - outer(X[, a_col], b1 + b2 * G)
  cppo_direct_probs_from_q(plogis(lin))
}

cppo_score_test <- function(X, Yidx, a_col, G, K, red,
                            w_cols = setdiff(seq_len(ncol(X)), a_col),
                            info = c("expected", "observed")) {
  info <- match.arg(info)
  M <- K - 1L
  n <- length(Yidx)
  theta0 <- c(red$alpha, red$beta, 0, 0)
  p <- length(theta0)

  # Score = -(gradient of nll).
  S <- -.cppo_natural_grad(theta0, X, Yidx, a_col, w_cols, G, M)

  if (info == "expected") {
    # I = sum_i E_theta0[ g_i g_i' ] = sum_i sum_k p_ik g_ik g_ik', where g_ik is
    # row i's score if its outcome were k. The sign of g does not matter.
    pr <- .cppo_natural_probs(theta0, X, a_col, w_cols, G, M)
    H <- matrix(0, p, p)
    for (k in seq_len(K)) {
      gk <- .cppo_natural_grad_rows(theta0, X, rep(k, n), a_col, w_cols, G, M)
      H <- H + crossprod(gk * sqrt(pmax(pr[, k], 0)))
    }
  } else {
    # Observed information: central-difference Hessian of the analytic
    # gradient, symmetrized. Kept for the verification script's contrast; NOT
    # used by the simulation -- see the note above.
    h <- 1e-5 * pmax(1, abs(theta0))
    H <- matrix(NA_real_, p, p)
    for (k in seq_len(p)) {
      tp <- theta0; tp[k] <- tp[k] + h[k]
      tm <- theta0; tm[k] <- tm[k] - h[k]
      H[, k] <- (.cppo_natural_grad(tp, X, Yidx, a_col, w_cols, G, M) -
                 .cppo_natural_grad(tm, X, Yidx, a_col, w_cols, G, M)) / (2 * h[k])
    }
    H <- (H + t(H)) / 2
  }

  idx_nuis <- seq_len(p - 2L)
  idx_test <- (p - 1L):p
  U <- S[idx_test]

  # Efficient information by Schur complement, with a guard on I_ll first: a
  # singular nuisance block means the reduced model itself is degenerate.
  diag_na <- list(min_eig_nuis = NA_real_, cond_nuis = NA_real_,
                  min_eig_eff = NA_real_, cond_eff = NA_real_, rank_eff = NA_integer_)
  I_eff <- NULL
  if (all(is.finite(H))) {
    I_ll <- H[idx_nuis, idx_nuis, drop = FALSE]
    e_ll <- eigen(I_ll, symmetric = TRUE, only.values = TRUE)$values
    diag_na$min_eig_nuis <- min(e_ll)
    diag_na$cond_nuis <- max(e_ll) / max(min(e_ll), .Machine$double.eps)
    if (min(e_ll) > 1e-10 * max(e_ll)) {
      I_eff <- H[idx_test, idx_test, drop = FALSE] -
        H[idx_test, idx_nuis, drop = FALSE] %*% solve(I_ll, H[idx_nuis, idx_test, drop = FALSE])
      I_eff <- (I_eff + t(I_eff)) / 2
      e_eff <- eigen(I_eff, symmetric = TRUE, only.values = TRUE)$values
      diag_na$min_eig_eff <- min(e_eff)
      diag_na$cond_eff <- max(e_eff) / max(min(e_eff), .Machine$double.eps)
      diag_na$rank_eff <- sum(e_eff > 1e-10 * max(e_eff))
    }
  }

  # No test unless I_eff is positive definite to a relative tolerance of 1e-10.
  stat <- NA_real_
  if (!is.null(I_eff) && isTRUE(diag_na$rank_eff == 2L) && diag_na$min_eig_eff > 0) {
    stat <- drop(crossprod(U, solve(I_eff, U)))
    if (is.finite(stat) && stat < 0 && stat > -1e-7) stat <- 0
  }

  c(list(
    stat = stat,
    df = 2,
    p = if (is.finite(stat)) stats::pchisq(stat, df = 2, lower.tail = FALSE) else NA_real_,
    score = S,
    U = U,
    I_eff = I_eff,
    info = info,
    # The nuisance score is ~0 iff the reduced fit is an interior optimum; large
    # values mean it is on the boundary. Per observation, so comparable across n.
    max_nuisance_score = max(abs(S[idx_nuis])),
    max_nuisance_score_per_n = max(abs(S[idx_nuis])) / n,
    info_ok = is.finite(stat)
  ), diag_na)
}

cppo_direct_predict <- function(fit, X, a_col, G) {
  eta <- drop(X %*% fit$beta)
  lin <- outer(-eta, fit$alpha, "+") - outer(fit$gamma * X[, a_col], G)
  cppo_direct_probs_from_q(plogis(lin))
}


## ---------------------------------------------------------------------------
## The method
## ---------------------------------------------------------------------------

fxn_cppo <- function(dat, test_dat, levels_y,
                     G = cppo_G(levels_y),
                     engine = c("vgam", "direct")) {

  engine <- match.arg(engine)
  K <- length(levels_y)
  M <- K - 1L
  warnings <- character()

  # The direct fitter's reparameterisation assumes the departure is at the
  # last cutpoint. For any other G the admissible region is a different set
  # of inequalities and the fallback below would be wrong, so it is disabled.
  last_cutpoint_G <- length(G) == M && all(G[-M] == 0) && G[M] == 1

  use_direct <- engine == "direct"

  # An outcome level with zero observations in BOTH arms is a programming
  # problem, not a statistical one: VGAM drops the level, M falls to K - 2, and
  # the constraint matrices built from `levels_y` no longer conform, which
  # surfaces as "constraint matrix has too many columns". Detect it and route
  # to the direct fitter, which keeps all K levels and handles the empty cell
  # as the boundary case it is.
  lvl_counts <- tabulate(match(as.character(dat$Y), levels_y), K)
  if (any(lvl_counts == 0L)) {
    warnings <- c(warnings, sprintf(
      "cppo: outcome level(s) %s unobserved; VGAM cannot be used, fitting by direct ML",
      paste(levels_y[lvl_counts == 0L], collapse = ", ")))
    # With the departing level itself unobserved the deviation parameter has
    # nothing to attach to: the constrained MLE puts gamma at exactly 0 (both
    # s_M and u active) and the statistic reduces numerically to the PO
    # statistic. That identity does NOT by itself establish the unconditional
    # law of the resulting adaptive statistic -- the support event is
    # data-dependent -- so the tag says what is known and no more. Recorded,
    # not corrected: see the policy note above.
    if (lvl_counts[K - 1L] == 0L) {
      warnings <- c(warnings,
        "cppo: departing level unobserved; deviation parameter unidentified, statistic reduces to PO's; chi-square_2 calibration not justified")
    }
    use_direct <- TRUE
  }

  # The score test is computed first, on every path, from a direct reduced fit
  # -- cheap (~10 ms) and identical to the reduced model the LRT uses on the
  # direct path. It depends only on that reduced fit, so it survives any
  # failure of the full model below.
  Yidx_all <- match(as.character(dat$Y), levels_y)
  X_all <- cbind(A = dat$A, W = dat$W)
  score <- NULL
  score_tag <- "cppo: score test unavailable (non-standard G or unmatched levels)"
  if (last_cutpoint_G && !any(is.na(Yidx_all))) {
    red0 <- tryCatch(po_direct_fit(X_all[, "W", drop = FALSE], Yidx_all, K = K),
                     error = function(e) NULL)
    if (is.null(red0) || !red0$converged) {
      score_tag <- "cppo: score test unavailable (reduced fit failed)"
    } else if (red0$on_boundary) {
      # A level unobserved in both arms: the null fit has a spacing at zero,
      # the nuisance score is not zero, and the test is not regular.
      score_tag <- "cppo: score test not regular (reduced fit on the boundary: outcome level unobserved)"
    } else {
      score <- tryCatch(cppo_score_test(X_all, Yidx_all, a_col = 1L, G = G, K = K, red = red0),
                        error = function(e) NULL)
      if (is.null(score) || !isTRUE(score$info_ok)) {
        score <- NULL
        score_tag <- "cppo: score test unavailable (information matrix not invertible)"
      }
    }
  }
  # The score test is CPPO's PRIMARY result. It occupies the generic
  # `stat / df / p_value` slots that every method's primary test uses, labeled
  # `test = "score"`; the constrained-ML LRT with chi-square_2 calibration is
  # the SENSITIVITY analysis and travels in the `*_alt` slots, labeled
  # `test_alt = "lrt"`. These fields are carried into EVERY return path below,
  # including the failures of the full fit.
  score_fields <- list(
    test = "score",
    stat = if (is.null(score)) NA_real_ else score$stat,
    df = if (is.null(score)) NA_real_ else 2,
    p_value = if (is.null(score)) NA_real_ else score$p,
    # Per-replicate diagnostics for the score test: a finite statistic from a
    # nearly singular efficient information matrix is exactly the sparse-data
    # failure to watch for.
    score_min_eig_eff = if (is.null(score)) NA_real_ else score$min_eig_eff,
    score_cond_eff = if (is.null(score)) NA_real_ else score$cond_eff,
    score_cond_nuis = if (is.null(score)) NA_real_ else score$cond_nuis,
    score_nuis_per_n = if (is.null(score)) NA_real_ else score$max_nuisance_score_per_n
  )
  if (is.null(score)) warnings <- c(warnings, score_tag)

  # A full-fit failure returns fit_ok = FALSE, no prediction and no LRT -- but
  # keeps whatever score test exists.
  fail_keep_score <- function(tags) {
    out <- null_fit(tags)
    out$stat <- NULL; out$df <- NULL; out$p_value <- NULL
    out$test_alt <- "lrt"
    out$stat_alt <- NA_real_; out$df_alt <- NA_real_; out$p_value_alt <- NA_real_
    c(out, score_fields)
  }

  if (!use_direct) {
    fit_full <- safe_fit(
      VGAM::vglm(
        Y ~ A + W,
        data = dat,
        family = VGAM::cumulative(link = "logitlink", parallel = FALSE, reverse = FALSE),
        constraints = cppo_constraints(levels_y, G, with_A = TRUE)
      )
    )

    fit_red <- safe_fit(
      VGAM::vglm(
        Y ~ W,
        data = dat,
        family = VGAM::cumulative(link = "logitlink", parallel = FALSE, reverse = FALSE),
        constraints = cppo_constraints(levels_y, G, with_A = FALSE)
      )
    )

    warnings <- c(fit_full$warnings, fit_red$warnings)

    vgam_ok <- fit_full$ok && fit_red$ok &&
      cppo_vglm_valid(fit_full$fit) && cppo_vglm_valid(fit_red$fit)

    # Boundary proximity is recorded whenever VGAM produced a fit at all, and
    # it does NOT trigger a refit: where VGAM returns a usable answer it agrees
    # with the constrained direct MLE to 3e-5, so there is nothing to fix. The
    # tag exists because chi-square_2 is the wrong reference there, which is a
    # question about the reference distribution and not about the estimate.
    boundary <- NA
    slack_min <- NA_real_
    if (fit_full$ok) {
      slack <- cppo_vglm_slack(fit_full$fit, with_A = TRUE)
      warnings <- c(warnings, cppo_boundary_tags(slack))
      # VGAM cannot land exactly on the boundary, so `boundary` here is the
      # thresholded version (eps = 1e-3 in cppo_boundary_tags); the direct path
      # below reads it off the active constraints. `slack_min` is recorded so
      # the processor can apply any threshold it likes to both engines alike.
      boundary <- length(cppo_boundary_tags(slack)) > 0L
      slack_min <- suppressWarnings(min(slack, na.rm = TRUE))
      if (!is.finite(slack_min)) slack_min <- NA_real_
    }

    if (vgam_ok) {
      tst <- vglm_lrt(fit_full$fit, fit_red$fit)

      # PREDICTION AT THE BOUNDARY. VGAM stops with slack ~1e-7 on an active
      # face; the constrained MLE has slack exactly 0 and assigns the departure
      # cell exactly zero probability. The two predictions agree in RPS to
      # ~1e-13 but differ in KL as 0.04 versus Inf -- an artifact of which
      # engine ran. So when VGAM's fit is at the boundary the prediction is
      # taken from the direct fitter, which reaches the limit exactly. The LRT
      # and everything else stay with VGAM (they agree to 1e-5 anyway).
      pred_engine <- "vgam"
      p_hat <- NA
      if (isTRUE(boundary) && last_cutpoint_G) {
        p_hat <- tryCatch({
          Yidx_b <- match(as.character(dat$Y), levels_y)
          X_b <- cbind(A = dat$A, W = dat$W)
          red_b <- po_direct_fit(X_b[, "W", drop = FALSE], Yidx_b, K = K)
          full_b <- cppo_direct_fit(X_b, Yidx_b, a_col = 1L, G = G, K = K, red = red_b)
          if (!full_b$converged) stop("direct refit for prediction did not converge")
          pr <- cppo_direct_predict(full_b, cbind(A = test_dat$A, W = test_dat$W), a_col = 1L, G = G)
          colnames(pr) <- levels_y
          pred_engine <- "direct"
          align_prob(pr, levels_y)
        }, error = function(e) NA)
      }
      if (!is.matrix(p_hat)) {
        p_hat <- tryCatch(
          align_prob(
            VGAM::predictvglm(fit_full$fit, newdata = test_dat, type = "response"),
            levels_y
          ),
          error = function(e) NA
        )
      }

      # Zero mass, structurally (aux_functions/zero_mass.R): the departure
      # category or the top category empty in either arm, or any level empty
      # in both. Applied as the limit to whichever prediction was produced --
      # a no-op for the departure category when the direct fitter already put
      # the cell at exactly zero; for an empty top cell the mass VGAM left
      # there (gamma stopped short of +Inf) is moved into K-2.
      zm <- zero_mass_cells(dat, levels_y, class = "cppo")
      p_hat <- cppo_zero_mass_limit(p_hat, test_dat, zm, levels_y)
      p_train <- tryCatch(align_prob(VGAM::fitted(fit_full$fit), levels_y), error = function(e) NA)
      warnings <- c(warnings, zero_mass_tag("cppo", zm, levels_y))

      return(c(list(
        fit_ok = TRUE,
        p_hat = p_hat,
        test_alt = "lrt",
        stat_alt = unname(tst["stat"]),
        df_alt = unname(tst["df"]),
        p_value_alt = unname(tst["p"]),
        warnings = warnings,
        boundary = boundary,
        slack_min = slack_min,
        engine = "vgam",
        pred_engine = pred_engine,
        zero_mass = any(zm),
        n_zero_mass_cells = sum(zm),
        min_train_prob = min_train_prob(p_train, dat, levels_y)
      ), score_fields))
    }

    # VGAM either errored, failed to converge, or produced a fit outside the
    # CPPO parameter space. Fall through to the constrained direct fit.
    if (!last_cutpoint_G) {
      return(fail_keep_score(c(
        warnings,
        "cppo: VGAM fit invalid and G is not the last-cutpoint indicator, so no constrained refit is available"
      )))
    }

    warnings <- c(warnings, "cppo: VGAM fit invalid or non-convergent; refit by constrained direct ML")
    use_direct <- TRUE
  }

  if (!last_cutpoint_G) {
    return(fail_keep_score(c(warnings, "cppo: direct engine requires G to be the last-cutpoint indicator")))
  }

  ## Constrained direct maximum likelihood for both models.
  Yidx <- match(as.character(dat$Y), levels_y)
  if (any(is.na(Yidx))) {
    return(fail_keep_score(c(warnings, "cppo: outcome levels do not match levels_y")))
  }

  X <- cbind(A = dat$A, W = dat$W)
  X_red <- X[, "W", drop = FALSE]

  # Reduced first; the full fit starts from it, which makes the LRT statistic
  # non-negative by construction.
  red <- tryCatch(po_direct_fit(X_red, Yidx, K = K), error = function(e) NULL)
  full <- if (is.null(red)) NULL else
    tryCatch(cppo_direct_fit(X, Yidx, a_col = 1L, G = G, K = K, red = red),
             error = function(e) NULL)

  if (is.null(full) || is.null(red)) {
    return(fail_keep_score(c(warnings, "cppo: direct fit failed")))
  }

  # A non-converged optimizer has not established the constrained maximum, so
  # neither the likelihood nor the predictions can be trusted. This is a
  # failure of the fit, reported as such.
  if (!full$converged || !red$converged) {
    return(fail_keep_score(c(warnings, sprintf(
      "cppo: direct optimizer did not converge (full: code %d, KKT %.2e, min obs prob %.2e; reduced: code %d, KKT %.2e, min obs prob %.2e)",
      full$optim_code, full$kkt_max_violation, full$min_obs_prob,
      red$optim_code, red$kkt_max_violation, red$min_obs_prob))))
  }

  # Boundary, read exactly off the active constraints of the full model.
  if (full$active_unexposed) {
    warnings <- c(warnings, "cppo: at the boundary -- cutpoint spacing (unexposed arm)")
  }
  if (full$active_exposed) {
    warnings <- c(warnings, "cppo: at the boundary -- deviation parameter (exposed arm)")
  }

  # (common A effect + deviation) vs none: two parameters. Referred to
  # chi-square_2 regardless of the boundary -- see the policy note at the top.
  df <- 2
  stat <- 2 * (full$loglik - red$loglik)
  if (is.finite(stat) && stat < 0 && stat > -1e-7) stat <- 0
  p <- if (is.finite(stat)) stats::pchisq(stat, df = df, lower.tail = FALSE) else NA_real_

  p_hat <- tryCatch({
    X_test <- cbind(A = test_dat$A, W = test_dat$W)
    pr <- cppo_direct_predict(full, X_test, a_col = 1L, G = G)
    colnames(pr) <- levels_y
    align_prob(pr, levels_y)
  }, error = function(e) NA)

  # Zero mass (see the VGAM path). The direct fitter attains the limit for the
  # departure category, so this is a no-op there up to rounding; an empty top
  # cell is moved into K-2 as on the VGAM path. The flag is recorded.
  zm <- zero_mass_cells(dat, levels_y, class = "cppo")
  p_hat <- cppo_zero_mass_limit(p_hat, test_dat, zm, levels_y)
  p_train <- tryCatch({
    pr <- cppo_direct_predict(full, X, a_col = 1L, G = G); colnames(pr) <- levels_y; pr
  }, error = function(e) NA)
  warnings <- c(warnings, zero_mass_tag("cppo", zm, levels_y))

  c(list(
    fit_ok = TRUE,
    p_hat = p_hat,
    test_alt = "lrt",
    stat_alt = stat,
    df_alt = df,
    p_value_alt = p,
    warnings = warnings,
    boundary = full$on_boundary,
    slack_min = min(full$slack_exposed, full$slack_unexposed),
    engine = "direct",
    pred_engine = "direct",
    zero_mass = any(zm),
    n_zero_mass_cells = sum(zm),
    min_train_prob = min_train_prob(p_train, dat, levels_y)
  ), score_fields)
}
