# process_main_results.R -- aggregates the per-array score files written by
# run_sims.R (out/job<id>_scores.csv) into the study's summary tables, all
# saved under summaries/ as .rds and .csv:
#
#   all_scores            every replicate row, as read
#   all_scores_decomposed the same rows joined to the approximation error
#                         A(M) of their model class, with the regret split
#                         into approximation and estimation parts
#   summary_results       marginal operating characteristics by
#                         (scenario, n, method): rejection rates, accuracy
#   decomposition_results the regret decomposition by (scenario, n, method)
#   paired_results        every method against `reference_method`, differenced
#                         within replicate
#   boundary_decomposition  CPPO's LRT split by whether its MLE was on the
#                         boundary (diagnostic)
#   score_diagnostics     conditioning diagnostics for CPPO's score test
#   design_sparsity       empty-cell rates by (scenario, n)
#
# Requires summaries/A_approximation_error.rds from build_A_table.R.

## ----message = F, warning = F----
library(dplyr)
library(tidyr)
library(tibble)

## -----------------------------
# The method every other method is compared against in the paired summary.
reference_method <- "po"

# WHY EVERY SUMMARY HERE IS UNCONDITIONAL
# ---------------------------------------
# `all_scores` carries per-replicate sparsity diagnostics (`n_empty_levels`,
# `cell_dep_exp`, `cell_dep_unexp`, `min_cell`). They are there for DIAGNOSIS --
# to explain why an unconditional defect exists and which fix to attempt -- and
# deliberately do NOT define reporting strata.
#
# Splitting a reported size or power on them would condition on a function of
# the realized outcome. For power that is fatal: under `cppo_alt` the emptiness
# of the departure cell is driven by b2, the very effect under test, so it is a
# post-treatment variable and the strata are not conditions an analyst could be
# in ex ante. For size it is merely unsound: size is P(reject | H0) over the
# joint distribution, which is what is bounded by alpha, and conditional size at
# a particular value of a data statistic has no obligation to equal alpha --
# non-constant conditional size is generic, and the reductio is conditioning on
# the p-value itself, where it is 0 or 1.
#
# Sparsity enters honestly as a DESIGN axis instead: n. See the design summary
# at the bottom, which reports empty-cell rates as a property of each
# (scenario, n) cell rather than as a partition of the replicates.

files <- list.files("out", pattern = "^job[0-9]+_scores\\.csv$", full.names = TRUE)

if (length(files) == 0L) {
  stop("No score files found in out/.")
}

all_scores <-
  bind_rows(lapply(files, read.csv, stringsAsFactors = FALSE)) %>%
  as_tibble() %>%
  # read.csv turns the empty warning string into NA; put it back so that
  # `warnings` is a character column with no missing values.
  mutate(warnings = ifelse(is.na(warnings), "", warnings))

## -----------------------------
# Record-level validation. Two kinds of check, treated differently on
# purpose:
#
#   HARD STOP   things that corrupt every downstream number and can never be
#               right: a (scenario, n, data_seed, method) appearing twice,
#               which happens the moment an array is re-run and the old
#               job file is left in out/. bind_rows() would double-count it
#               silently.
#   WARNING     things that describe an incomplete or exploratory run rather
#               than a broken one: a seed missing some methods, a reference
#               method absent, a cell with too few replicates. A three-method
#               single-array debug run must still process; it just says so.
dups <-
  all_scores %>%
  count(scenario, n, data_seed, method, name = "n_records") %>%
  filter(n_records != 1L)

if (nrow(dups) > 0L) {
  print(dups)
  stop("Duplicate (scenario, n, data_seed, method) records: ", nrow(dups),
       " keys. A re-run array has probably left its old job file in out/.")
}

# Every seed should carry the same SET of methods -- compared as a set, not a
# count, so that method substitution across files cannot slip through. A seed
# that does not is reported, not dropped: the marginal summary is per method
# anyway, and the paired summary already restricts itself to seeds where both
# members exist.
methods_seen <- sort(unique(all_scores$method))
methods_key <- paste(methods_seen, collapse = "|")
incomplete <-
  all_scores %>%
  group_by(scenario, n, data_seed) %>%
  summarize(methods_here = paste(sort(unique(method)), collapse = "|"), .groups = "drop") %>%
  filter(methods_here != methods_key)

if (nrow(incomplete) > 0L) {
  warning(sprintf(
    "%d of %d seeds do not carry all %d methods (%s). Paired comparisons use only complete pairs.",
    nrow(incomplete), n_distinct(paste(all_scores$scenario, all_scores$n, all_scores$data_seed)),
    length(methods_seen), paste(methods_seen, collapse = ", ")), call. = FALSE)
}

have_reference <- reference_method %in% methods_seen
if (!have_reference) {
  warning(sprintf(
    "Reference method `%s` is not in these results (methods: %s); the paired summary is skipped.",
    reference_method, paste(methods_seen, collapse = ", ")), call. = FALSE)
}

# Small helpers so that an empty or singleton cell yields NA, never NaN or an
# error. `x` is already subset to the rows that qualify.
safe_mean <- function(x) if (length(x) == 0L) NA_real_ else mean(x)
safe_prop_mcse <- function(p, m) if (is.na(p) || m < 1L) NA_real_ else sqrt(p * (1 - p) / m)
safe_mean_mcse <- function(x) if (length(x) < 2L) NA_real_ else stats::sd(x) / sqrt(length(x))

dir.create("summaries", recursive = TRUE, showWarnings = FALSE)
saveRDS(all_scores, "summaries/all_scores.rds")


## -----------------------------
# Provenance check. Pooling score files produced by different tsco builds is a
# silent way to average across a bug fix, so this is an error, not a note.
if (all(c("tsco_commit", "tsco_dirty") %in% names(all_scores))) {

  prov <- all_scores %>% distinct(tsco_version, tsco_commit, tsco_dirty)

  if (nrow(prov) > 1L) {
    print(prov)
    stop("Score files were produced by more than one tsco build (see above).")
  }

  cat("tsco build: version ", prov$tsco_version,
      ", commit ", ifelse(is.na(prov$tsco_commit), "UNRECORDED", prov$tsco_commit),
      ifelse(isTRUE(prov$tsco_dirty), " (MODIFIED working tree)", ""), "\n", sep = "")

  if (is.na(prov$tsco_commit)) {
    warning("These results do not identify the tsco source that produced them.",
            call. = FALSE)
  }
} else {
  warning("Score files predate the provenance columns; the tsco build is unknown.",
          call. = FALSE)
}


## -----------------------------
# The population approximation error A(M) of each model class under each DGM,
# computed exactly in sim_functions/kl_projection.R. The simulation already
# reports T_n -- `total_div` and `rps` are excess risks relative to the oracle
# -- so the estimation error is one join and one subtraction:
#
#     est_div                  = total_div - approx_div
#     rps_estimation_residual  = rps       - rps_at_projection
#
# The names follow the manuscript's T_n = A + E_n (total = approximation +
# estimation). `approx_div` IS the class's minimum KL approximation regret,
# inf_theta KL(p, q_theta), computed exactly. The RPS
# quantity is NOT the class's minimum RPS: it is RPS evaluated at the KL
# projection theta*_KL, so it is called `rps_at_projection`, and the
# difference is an ESTIMATION RESIDUAL -- how far the MLE's RPS sits from its
# own target -- not an RPS approximation/estimation split. It is evaluated at
# theta*_KL rather than minimized because thetahat converges to theta*_KL; at
# the RPS minimizer the residual would converge to a positive constant instead
# of zero. It CAN be negative in finite samples and is not clipped.
#
# NON-NEGATIVITY OF est_div IS EXACT, NOT ASYMPTOTIC. theta*_KL was found by
# minimizing KL on the SAME quadrature grid the replicates are scored on, and
# every accepted fit is a member of the class, so total_div >= approx_div holds for every
# finite replicate. A negative value therefore means a bug -- projection not at
# its optimum, a fit outside the class, or inconsistent grids -- and is a hard
# stop below, not a footnote.
A_path <- "summaries/A_approximation_error.rds"

if (!file.exists(A_path)) {
  stop("Missing ", A_path, ". Build it with sim_functions/kl_projection.R ",
       "before processing results.")
}

A_raw <- readRDS(A_path) %>% as_tibble()

# The A table is built by build_A_table.R and stamped with the tsco build that
# produced its TsCO projections; it must be the same build as the score files.
if ("tsco_commit" %in% names(A_raw) && exists("prov")) {
  a_commit <- unique(A_raw$tsco_commit)
  if (length(a_commit) != 1L || !identical(a_commit, prov$tsco_commit)) {
    warning(sprintf("A table was built with tsco commit %s; score files carry %s. Re-run build_A_table.R.",
                    paste(a_commit, collapse = "|"), prov$tsco_commit), call. = FALSE)
  }
} else if (!"tsco_commit" %in% names(A_raw)) {
  warning("A table carries no tsco provenance; rebuild it with build_A_table.R.", call. = FALSE)
}

A_tab <- A_raw %>% select(scenario, method, approx_div, rps_at_projection, brier_at_projection)

missing_A <-
  all_scores %>%
  distinct(scenario, method) %>%
  anti_join(A_tab, by = c("scenario", "method"))

if (nrow(missing_A) > 0L) {
  print(missing_A)
  stop("No approximation error A(M) for the (scenario, method) pairs above.")
}

scored <-
  all_scores %>%
  left_join(A_tab, by = c("scenario", "method")) %>%
  mutate(
    est_div = total_div - approx_div,
    rps_estimation_residual = rps - rps_at_projection,
    brier_estimation_residual = brier - brier_at_projection
  )

est_div_min <- suppressWarnings(min(scored$est_div[scored$pred_ok & is.finite(scored$est_div)]))
if (is.finite(est_div_min) && est_div_min < -1e-10) {
  print(scored %>% filter(pred_ok, est_div < -1e-10) %>%
          select(scenario, n, method, data_seed, total_div, approx_div, est_div))
  stop(sprintf("est_div < 0 (min %.3e): a fit scored below its class's exact KL minimum. ",
               est_div_min),
       "Check the projection, the fit's class membership, and the quadrature grids.")
}

# Each method's PRIMARY test type must be one thing. `test` is carried on every
# row ("lrt" for po, mr, tsco_*; "score" for cppo); a method with two types
# means score files from incompatible code versions were pooled.
test_types <-
  scored %>%
  group_by(method) %>%
  summarize(n_types = n_distinct(test), types = paste(sort(unique(test)), collapse = "|"), .groups = "drop")
if (any(test_types$n_types != 1L)) {
  print(test_types)
  stop("A method reports more than one primary test type; score files are from incompatible versions.")
}

# ZERO MASS <=> INFINITE KL (aux_functions/zero_mass.R). Each wrapper flags
# the (arm, category) cells its class's MLE puts at exactly zero
# and pushes p_hat to that limit, so an infinite KL must coincide with the flag
# and vice versa. A finite KL with the flag set means a wrapper failed to apply
# the limit; an infinite KL without it means a zero-mass mechanism the
# structural rule does not know about (separation along W, say) -- either way
# a stop, because frac_div_infinite would otherwise be a stopping-rule artifact.
if ("zero_mass" %in% names(scored)) {
  zm_chk <- scored %>% filter(pred_ok, !is.na(zero_mass)) %>%
    mutate(div_inf = !is.finite(total_div)) %>%
    filter(div_inf != zero_mass)
  if (nrow(zm_chk) > 0L) {
    print(zm_chk %>% count(method, zero_mass, div_inf))
    stop("Infinite KL and the zero_mass flag disagree on ", nrow(zm_chk), " rows (see above).")
  }
  # The empirical backstop: a tiny fitted training-cell probability without a
  # structural flag. Reported, not a stop -- it is the rare W-separation case.
  backstop <- scored %>% filter(pred_ok, !is.na(min_train_prob), !zero_mass, min_train_prob < 1e-8)
  if (nrow(backstop) > 0L) {
    warning(sprintf("%d rows have min_train_prob < 1e-8 without a zero_mass flag (possible separation along W): %s",
                    nrow(backstop), paste(unique(backstop$method), collapse = ", ")), call. = FALSE)
  }
}

saveRDS(scored, "summaries/all_scores_decomposed.rds")


## -----------------------------
# Marginal summary. Every mean carries a Monte Carlo standard error.
#
# THE TEST OUTCOME IS THREE-WAY, and nothing here is called plain "rejection":
#
#   p_reject          P(test computed AND rejects)      -- unconditional
#   p_retain          P(test computed AND does not)     -- unconditional
#   p_no_test         P(no test could be computed)      -- unconditional
#   rejection_given_test = p_reject / (1 - p_no_test)   -- CONDITIONAL on a test
#
# The three unconditional rows sum to one. `p_reject` is also the operating
# characteristic of the rule "no test -> do not reject"; whether that is the
# rule an analyst would follow is a modeling statement, so both it and the
# conditional rate are given and the reader chooses with the failure rate in
# view.
#
# WHICH TEST. `test` names each method's PRIMARY test: the LRT for po, mr and
# tsco_*, and the efficient Rao score test for cppo, because cppo's LRT has
# its full-model MLE on the boundary in most sparse draws and its chi-square_2
# calibration is not justified there (see methods/cppo.R). That LRT is cppo's
# SENSITIVITY analysis and appears in the `*_alt` columns with its own
# three-way outcome. A table that compares p_reject across methods therefore
# compares each method's defensible test; the `test` column says which.
#
# KL is summarized by the median, since a single separated fit makes the mean
# infinite.
summ <-
  scored %>%
  group_by(scenario, n, method) %>%
  summarize(
    n_rep = n(),
    fit_ok_rate = mean(fit_ok),
    test_ok_rate = mean(test_ok),
    pred_ok_rate = mean(pred_ok),
    test = first(test),
    p_reject = mean(reject),
    p_retain = mean(test_ok & !reject),
    p_no_test = mean(!test_ok),
    rejection_given_test = safe_mean(reject[test_ok]),
    rejection_given_test_mcse = safe_prop_mcse(rejection_given_test, sum(test_ok)),
    # Alternative test, where a method supplies one (cppo: the constrained-ML
    # LRT with chi-square_2 calibration, as sensitivity analysis). Same
    # three-way outcome, summing to one. NA for methods without one.
    test_alt = if (all(is.na(test_alt))) NA_character_ else first(test_alt[!is.na(test_alt)]),
    p_reject_alt = if (all(is.na(test_alt))) NA_real_ else mean(reject_alt),
    p_retain_alt = if (all(is.na(test_alt))) NA_real_ else mean(test_ok_alt & !reject_alt),
    p_no_test_alt = if (all(is.na(test_alt))) NA_real_ else mean(!test_ok_alt),
    rejection_given_test_alt = if (any(test_ok_alt)) safe_mean(reject_alt[test_ok_alt]) else NA_real_,
    mean_rps = safe_mean(rps[pred_ok]),
    rps_mcse = safe_mean_mcse(rps[pred_ok]),
    mean_brier = safe_mean(brier[pred_ok]),
    brier_mcse = safe_mean_mcse(brier[pred_ok]),
    mean_mae = safe_mean(mae[pred_ok]),
    median_total_div = if (any(pred_ok)) median(total_div[pred_ok]) else NA_real_,
    frac_div_infinite = safe_mean(!is.finite(total_div[pred_ok])),
    # The class's own MLE put zero mass on a cell with positive true
    # probability -- equal to frac_div_infinite by construction (checked above).
    # This is a finding about the class in a sparse design, not a failure.
    zero_mass_rate = safe_mean(zero_mass[pred_ok]),
    min_train_prob_min = if (any(pred_ok & is.finite(min_train_prob))) min(min_train_prob[pred_ok], na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

stopifnot("primary three-way outcome does not sum to one" =
            isTRUE(all.equal(summ$p_reject + summ$p_retain + summ$p_no_test, rep(1, nrow(summ)))))
has_alt <- !is.na(summ$test_alt)
stopifnot("alternative three-way outcome does not sum to one" =
            isTRUE(all.equal((summ$p_reject_alt + summ$p_retain_alt + summ$p_no_test_alt)[has_alt],
                             rep(1, sum(has_alt)))))

saveRDS(summ, "summaries/summary_results.rds")
write.csv(summ, "summaries/summary_results.csv", row.names = FALSE)


## -----------------------------
# The regret decomposition: T_n = A + E_n, with A the exact approximation
# regret and E_n the finite-sample estimation regret.
#
# n * E_n^KL AS AN EFFECTIVE-DIMENSION DIAGNOSTIC -- with three caveats:
#
#   (i)  Under regularity (interior pseudo-true parameter, asymptotic
#        normality), n*E_n -> (1/2) Z' H Z with Z ~ N(0, H^-1 J H^-1): a
#        weighted sum of chi-square_1's whose MEAN is (1/2) tr(J H^-1), the
#        Takeuchi quantity. That is the number to compare the mean of n*E_n
#        against. Only under CORRECT specification does J = H and the limit
#        collapse to (1/2) chi-square_d with mean d/2.
#   (ii) The Wilson-Hilferty median heuristic -- median of (1/2) chi-square_d
#        ~ (d/2)(1 - 2/(9d))^3, i.e. 3.18 against a mean of 3.5 at d = 7 --
#        therefore applies ONLY where the class contains the truth. Under
#        misspecification the median of a weighted chi-square sum has no such
#        closed form, and a median-vs-mean gap there is not interpretable.
#   (iii) None of this holds in a cell where the fit is routinely on the
#        boundary, unidentified, separated or rank-deficient. CPPO under
#        `cppo_alt` at n = 200 (boundary rate ~0.6) is such a cell: n*E_n is
#        reported but is not an effective dimension there.
#
# MEAN VERSUS MEDIAN. A single separated fit makes `total_div` infinite, and if that
# event has positive probability then E[E_n^KL] IS infinite -- so the
# finite-only mean below is a conditional diagnostic, not an estimate of
# E[E_n]. It is reported with `frac_div_infinite` beside it and must not carry
# an effective-dimension claim unless that fraction is zero. The median is
# always defined but is ITSELF infinite when frac_div_infinite > 0.5 -- which
# happens for mr and cppo under `cppo_alt` at n = 200, where the departure
# cell is empty in ~64% of draws and both classes zero it (see
# aux_functions/zero_mass.R). That is a property of those classes in a sparse
# design and one of the reasons RPS carries the headline comparison.
decomp <-
  scored %>%
  filter(pred_ok) %>%
  group_by(scenario, n, method) %>%
  summarize(
    n_rep = n(),
    approx_div = first(approx_div),
    median_est_div = median(est_div),
    n_median_est_div = first(n) * median(est_div),
    frac_div_infinite = mean(!is.finite(est_div)),
    n_div_finite = sum(is.finite(est_div)),
    mean_est_div_finite = safe_mean(est_div[is.finite(est_div)]),
    est_div_mcse = safe_mean_mcse(est_div[is.finite(est_div)]),
    n_mean_est_div_finite = first(n) * mean_est_div_finite,
    mean_rps = mean(rps),
    rps_at_projection = first(rps_at_projection),
    mean_rps_estimation_residual = mean(rps_estimation_residual),
    rps_estimation_residual_mcse = safe_mean_mcse(rps_estimation_residual),
    # The additive components are reported; no "share", because the residual
    # can be negative and a ratio would then exceed one.
    .groups = "drop"
  )

saveRDS(decomp, "summaries/decomposition_results.rds")
write.csv(decomp, "summaries/decomposition_results.csv", row.names = FALSE)


## -----------------------------
# Paired summary. Every method sees the same dataset within a replicate, so
# differencing on `data_seed` before averaging removes the replicate-level
# variation that is common to all methods. The resulting Monte Carlo error is
# typically far smaller than that of the difference of two marginal means, and
# it is what decides whether the simulation can separate the methods at this
# number of replicates.
#
# `n_paired` matters: a seed contributes only if both methods predicted
# successfully on it, so a method that fails often is compared on an easier
# subset. Read `n_paired` alongside `mean_diff`.
#
# The difference splits exactly, because A is a constant within (scenario,
# method):
#
#     mean_diff  =  A_diff            +  est_diff
#                   (approximation)      (estimation)
#
# A_diff is exact and carries no Monte Carlo error, so est_diff inherits
# diff_mcse unchanged. This is the decomposition's payoff: it says whether a
# method wins because its class fits the truth better or because it estimates
# more cheaply, and those two have different implications for a referee.
#
# RELATIVE DIFFERENCE. `rel_diff` is the ratio of means mean(diff) /
# mean(R_ref): the percent change in EXPECTED score relative to the reference
# (as a fraction; multiply by 100 to report). It is a ratio of two means from
# the same replicates, so its Monte Carlo error has to carry their covariance.
# The delta-method linearization that does not divide by mean(diff) -- which
# is near zero for a model that ties the reference -- is
#
#     mcse(rel_diff) = mcse( diff_i - rel_diff * R_ref_i ) / mean(R_ref)
#
# i.e. the MCSE of the mean of the linearization residuals, scaled by the
# denominator. This is NOT the mean of per-replicate ratios diff_i / R_ref_i,
# which is a different estimand (weighted by 1 / R_ref_i and unstable when a
# replicate's reference score is small).
paired <- NULL
if (have_reference) paired <-
  scored %>%
  filter(pred_ok) %>%
  select(scenario, n, data_seed, method, rps, brier,
         A_rps = rps_at_projection, A_brier = brier_at_projection) %>%
  pivot_longer(
    c(rps, brier, A_rps, A_brier),
    names_to = c("quantity", "metric"),
    names_pattern = "^(A_)?(rps|brier)$",
    values_to = "value"
  ) %>%
  mutate(quantity = ifelse(quantity == "A_", "A", "R")) %>%
  pivot_wider(names_from = quantity, values_from = value) %>%
  group_by(scenario, n, data_seed, metric) %>%
  filter(any(method == reference_method)) %>%
  mutate(R_ref = R[method == reference_method],
         A_ref = A[method == reference_method]) %>%
  ungroup() %>%
  filter(method != reference_method) %>%
  mutate(diff = R - R_ref, A_diff = A - A_ref) %>%
  group_by(scenario, n, method, metric) %>%
  summarize(
    n_paired = n(),
    mean_diff = mean(diff),
    diff_mcse = safe_mean_mcse(diff),
    # Negative favors `method` over the reference.
    lower = mean_diff - 1.96 * diff_mcse,
    upper = mean_diff + 1.96 * diff_mcse,
    # Exact, no Monte Carlo error. For metric == "rps" this is the difference
    # in RPS AT THE KL PROJECTIONS, not in minimum-RPS approximation regret --
    # see the naming note above the join.
    at_projection_diff = first(A_diff),
    estimation_diff = mean_diff - first(A_diff),
    # Relative to the reference: ratio of means, delta-method MCSE (see the
    # note above). `rel_lower` / `rel_upper` are +/- 1.96 MCSE.
    rel_diff = mean(diff) / mean(R_ref),
    rel_diff_mcse = safe_mean_mcse(diff - rel_diff * R_ref) / mean(R_ref),
    rel_lower = rel_diff - 1.96 * rel_diff_mcse,
    rel_upper = rel_diff + 1.96 * rel_diff_mcse,
    .groups = "drop"
  )

if (!is.null(paired)) {
  saveRDS(paired, "summaries/paired_results.rds")
  write.csv(paired, "summaries/paired_results.csv", row.names = FALSE)
}


## -----------------------------
# Boundary decomposition of CPPO's LRT. The boundary is a property of the
# FULL-model MLE, so it concerns the LRT -- cppo's alternative test in the
# `*_alt` columns -- and not the primary score test, which never computes
# that MLE. `p_reject_alt` above is unconditional:
# the LRT with chi-square_2 calibration applied to every replicate, boundary or
# not. This table is the diagnostic decomposition underneath it:
#
#   boundary_rate            P(constrained MLE on the boundary), by the
#                            engine's own flag (exact active set on the direct
#                            path; slack < 1e-3 on the VGAM path)
#   boundary_rate_1e4 / 1e3 / 1e2
#                            the same from the recorded `slack_min` at three
#                            thresholds, applied identically to both engines,
#                            so the rate is not hostage to one hidden cutoff
#   lrt_rejection_given_test_interior
#                            P(LRT rejects | LRT computed, interior).
#                            CONDITIONAL on a function of the outcome and
#                            labeled so; it is not the method's size or power.
#   lrt_rejection_given_test_boundary
#                            P(LRT rejects | LRT computed, boundary), for
#                            completeness
#   score_p_reject_interior / _boundary
#                            the primary score test's unconditional rejection
#                            within the same split, for the contrast
#
# The boundary event is never used to drop replicates: under `cppo_alt` it is
# driven by b2, the effect under test.
if ("boundary" %in% names(scored)) {

  bdry <-
    scored %>%
    filter(fit_ok, !is.na(boundary), test_alt %in% "lrt") %>%
    group_by(scenario, n, method) %>%
    summarize(
      n_fit = n(),
      boundary_rate = mean(boundary),
      boundary_mcse = safe_prop_mcse(boundary_rate, n_fit),
      boundary_rate_1e4 = safe_mean(slack_min[is.finite(slack_min)] < 1e-4),
      boundary_rate_1e3 = safe_mean(slack_min[is.finite(slack_min)] < 1e-3),
      boundary_rate_1e2 = safe_mean(slack_min[is.finite(slack_min)] < 1e-2),
      n_interior = sum(!boundary & test_ok_alt),
      lrt_rejection_given_test_interior = safe_mean(reject_alt[!boundary & test_ok_alt]),
      lrt_rejection_given_test_interior_mcse = safe_prop_mcse(lrt_rejection_given_test_interior, n_interior),
      n_boundary = sum(boundary & test_ok_alt),
      lrt_rejection_given_test_boundary = safe_mean(reject_alt[boundary & test_ok_alt]),
      score_p_reject_interior = safe_mean(reject[!boundary]),
      score_p_reject_boundary = safe_mean(reject[boundary]),
      # Which fitter produced the numbers.
      share_direct = mean(engine == "direct", na.rm = TRUE),
      .groups = "drop"
    )

  saveRDS(bdry, "summaries/boundary_decomposition.rds")
  write.csv(bdry, "summaries/boundary_decomposition.csv", row.names = FALSE)
}


## -----------------------------
# Score-test diagnostics. The score test is CPPO's primary result, and
# Peterson and Harrell (1990, Section 7) warn that score tests
# misbehave with sparse cells and near-singular information. These columns say
# whether that happened: availability, the efficient information's smallest
# eigenvalue and condition number, the nuisance block's condition number, and
# the per-observation nuisance score at the reduced fit against the reduced
# optimizer's KKT tolerance of 1e-6.
if ("score_min_eig_eff" %in% names(scored)) {
  score_diag <-
    scored %>%
    filter(test == "score") %>%
    group_by(scenario, n, method) %>%
    summarize(
      n_rep = n(),
      score_available = mean(test_ok),
      n_score = sum(test_ok),
      min_eig_eff_min = if (n_score > 0) min(score_min_eig_eff, na.rm = TRUE) else NA_real_,
      min_eig_eff_q05 = if (n_score > 0) unname(quantile(score_min_eig_eff, 0.05, na.rm = TRUE)) else NA_real_,
      min_eig_eff_median = if (n_score > 0) median(score_min_eig_eff, na.rm = TRUE) else NA_real_,
      cond_eff_median = if (n_score > 0) median(score_cond_eff, na.rm = TRUE) else NA_real_,
      cond_eff_max = if (n_score > 0) max(score_cond_eff, na.rm = TRUE) else NA_real_,
      cond_nuis_median = if (n_score > 0) median(score_cond_nuis, na.rm = TRUE) else NA_real_,
      cond_nuis_max = if (n_score > 0) max(score_cond_nuis, na.rm = TRUE) else NA_real_,
      nuis_per_n_max = if (n_score > 0) max(score_nuis_per_n, na.rm = TRUE) else NA_real_,
      nuis_exceeds_kkt_tol = if (n_score > 0) mean(score_nuis_per_n > 1e-6, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    )
  if (nrow(score_diag) > 0L) {
    saveRDS(score_diag, "summaries/score_diagnostics.rds")
    write.csv(score_diag, "summaries/score_diagnostics.csv", row.names = FALSE)
  }
}


## -----------------------------
# Design summary: how sparse each (scenario, n) cell is. This is a property of
# the DESIGN, reported so that the n axis can be read as the sparsity axis --
# `cppo_alt` runs 64% / 33% / 11% exposed-empty at n = 200 / 500 / 1000. It is
# emphatically NOT a partition of the replicates; see the note at the top.
design <-
  all_scores %>%
  distinct(scenario, n, data_seed, n_empty_levels, cell_dep_exp, cell_dep_unexp, min_cell) %>%
  group_by(scenario, n) %>%
  summarize(
    n_datasets = n(),
    rate_dep_exp_empty = mean(cell_dep_exp == 0),
    rate_dep_unexp_empty = mean(cell_dep_unexp == 0),
    rate_level_absent = mean(n_empty_levels > 0),
    median_min_cell = median(min_cell),
    .groups = "drop"
  )

saveRDS(design, "summaries/design_sparsity.rds")
write.csv(design, "summaries/design_sparsity.csv", row.names = FALSE)


## -----------------------------
# Treatment effects on the probability scale. score_method() stores, per
# replicate, the marginal probability of each category in each arm under
# the fit (risk_hat_a<a>_k<k>) and under the truth (risk_true_*), averaged
# over W on the evaluation grid. The risk difference
#
#     Delta_k = r_k(1) - r_k(0),   r_k(a) = E_W[ Pr(Y = k | A = a, W) ]
#
# is the one effect scale on which all model classes are comparable, and
# for k = 5 it is the mortality effect of the ECMO example -- the quantity
# PO is forced to get wrong when the treatment moves the non-fatal
# categories without moving death. Reported per (scenario, n, method,
# category): the true value, bias of the estimate with its MCSE, and RMSE
# (MCSE of the RMSE by the delta method from the MCSE of the MSE). Bias that
# does not shrink with n is approximation error on this estimand; RMSE says
# whether the extra variance of a richer class eats its bias advantage at
# the sample sizes run. Score files from before these columns existed are
# skipped with a message.
risk_cols <- grep("^risk_hat_a[01]_k", names(all_scores), value = TRUE)
rd <- NULL
if (length(risk_cols) > 0L) {
  rd_long <-
    scored %>%
    filter(pred_ok) %>%
    select(scenario, n, method, data_seed, starts_with("risk_hat_"), starts_with("risk_true_")) %>%
    pivot_longer(starts_with("risk_"),
                 names_to = c("which", "arm", "category"),
                 names_pattern = "^risk_(hat|true)_a([01])_k(.+)$",
                 values_to = "risk") %>%
    pivot_wider(names_from = c(which, arm), values_from = risk, names_glue = "{which}_a{arm}") %>%
    mutate(rd_hat = hat_a1 - hat_a0, rd_true = true_a1 - true_a0)

  rd <-
    rd_long %>%
    group_by(scenario, n, method, category) %>%
    summarize(
      n_rep = n(),
      rd_true = first(rd_true),
      risk_true_a0 = first(true_a0),
      risk_true_a1 = first(true_a1),
      mean_rd_hat = mean(rd_hat),
      bias = mean(rd_hat - rd_true),
      bias_mcse = safe_mean_mcse(rd_hat - rd_true),
      rmse = sqrt(mean((rd_hat - rd_true)^2)),
      rmse_mcse = safe_mean_mcse((rd_hat - rd_true)^2) / (2 * rmse),
      .groups = "drop"
    )

  # Paired against the reference on absolute error, as for RPS: negative
  # favors the method.
  rd_paired <- NULL
  if (have_reference) rd_paired <-
    rd_long %>%
    mutate(abs_err = abs(rd_hat - rd_true)) %>%
    group_by(scenario, n, data_seed, category) %>%
    filter(any(method == reference_method)) %>%
    mutate(abs_err_ref = abs_err[method == reference_method]) %>%
    ungroup() %>%
    filter(method != reference_method) %>%
    group_by(scenario, n, method, category) %>%
    summarize(
      n_paired = n(),
      mean_abs_err_diff = mean(abs_err - abs_err_ref),
      abs_err_diff_mcse = safe_mean_mcse(abs_err - abs_err_ref),
      .groups = "drop"
    )

  saveRDS(rd, "summaries/risk_difference_results.rds")
  write.csv(rd, "summaries/risk_difference_results.csv", row.names = FALSE)
  if (!is.null(rd_paired)) {
    saveRDS(rd_paired, "summaries/risk_difference_paired.rds")
    write.csv(rd_paired, "summaries/risk_difference_paired.csv", row.names = FALSE)
  }
} else {
  message("No risk_hat_* columns in the score files (run predates marginal risks); ",
          "skipping the risk-difference summary.")
}


## -----------------------------
cat("\n--- marginal ---\n")
print(summ)

cat("\n--- regret decomposition (approx_div exact; rps_at_projection is NOT min-RPS) ---\n")
print(decomp)

if (!is.null(paired)) {
  cat("\n--- paired vs '", reference_method, "' (negative favors the method) ---\n", sep = "")
  print(paired)
}

if (!is.null(rd)) {
  cat("\n--- risk difference, top category (bias and RMSE of Delta_5 = r_5(1) - r_5(0)) ---\n")
  print(rd %>% filter(category == max(category)))
}

if (exists("bdry")) {
  cat("\n--- boundary decomposition of cppo's LRT (alt test); lrt_rejection_given_test_* are CONDITIONAL ---\n")
  print(bdry)
}

if (exists("score_diag") && nrow(score_diag) > 0L) {
  cat("\n--- score-test diagnostics (primary test for cppo) ---\n")
  print(score_diag)
}

cat("\n--- design sparsity (context for the n axis, NOT a stratification) ---\n")
print(design)
