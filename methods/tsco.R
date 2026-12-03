# Two-stage conditional odds, fitted with the tsco package. Stage 1 is always
# a proportional-odds model for Y given Y < C; stage 2 models the collapsed
# outcome {Y < C, C, ..., K} as either PO (fxn_tsco_popo) or multinomial
# (fxn_tsco_pomr). Both variants share the joint likelihood-ratio test that
# tsco::summary() reports for the A term, which carries the stage-1 and
# stage-2 coefficients for A together.

tsco_lrt <- function(fit) {
  s <- summary(fit, joint_test = "LRT")

  if (!("A" %in% rownames(s$joint_tests))) {
    return(c(stat = NA_real_, df = NA_real_, p = NA_real_))
  }

  c(
    stat = s$joint_tests["A", "Chisq"],
    df = s$joint_tests["A", "df"],
    p = s$joint_tests["A", "Pr(>Chisq)"]
  )
}

# The zero-mass limit of a fitted tsco model, taken stage by stage so that the
# combined probabilities are rebuilt from valid stage distributions:
#   stage 1 (PO over the lower levels): flagged lower cells zeroed, rows
#     renormalized, the one-sided case giving the remaining level all of the
#     conditional mass (zero_and_renorm);
#   stage 2 (collapsed outcome): multinomial with >= 2 upper levels -> the
#     limit on the log scale from VGAM's link predictions (mr_limit_probs),
#     since a diverging A coefficient comes with extreme W slopes at the outer
#     quadrature nodes; PO or binary -> zero_and_renorm on the collapsed
#     probabilities, the collapsed lower class flagged iff every lower level is.
# Then p(k) = p1(k | lower) * p2(lower) for lower levels and p2(k) above.
tsco_zero_mass_limit <- function(fit, test_dat, zm, levels_y) {
  st <- predict(fit, newdata = test_dat, type = "stage")
  lower_levels <- setdiff(levels_y, fit$upper_levels)
  upper_levels <- fit$upper_levels
  low_lab <- fit$lower_collapsed_label
  cats2 <- fit$collapsed_levels                          # low_lab, then the upper levels
  collapsed <- list(label = low_lab, levels = lower_levels)

  p1 <- align_prob(st$stage1_conditional, lower_levels)
  p1 <- zero_and_renorm(p1, zero_rows(zm, test_dat, lower_levels))

  zero2 <- zero_rows(zm, test_dat, cats2, collapsed = collapsed)
  if (identical(fit$stage2, "multinomial") && length(upper_levels) >= 2L) {
    eta2 <- VGAM::predictvglm(fit$fit_stage2, newdata = test_dat, type = "link")
    fit_cats2 <- fit$fit_stage2@extra$colnames.y          # reference (lower class) first
    if (length(fit_cats2) != ncol(eta2) + 1L) stop("unexpected stage-2 link columns")
    p2 <- mr_limit_probs(eta2, fit_cats2, zero2[, fit_cats2, drop = FALSE])
    p2 <- align_prob(p2, cats2)
  } else {
    p2 <- zero_and_renorm(align_prob(st$stage2_collapsed, cats2), zero2)
  }

  p <- matrix(0, nrow = nrow(test_dat), ncol = length(levels_y), dimnames = list(NULL, levels_y))
  p[, lower_levels] <- p1 * p2[, low_lab]
  p[, upper_levels] <- p2[, upper_levels, drop = FALSE]
  p
}

fxn_tsco <- function(dat, test_dat, levels_y, cutoff_level, stage1, stage2) {

  fit_obj <- safe_fit(
    tsco::tsco(
      Y ~ A + W,
      data = dat,
      levels = levels_y,
      cutoff_level = cutoff_level,
      stage1 = stage1,
      stage2 = stage2,
      warn_degenerate = FALSE
    )
  )

  # Empty upper partition. When no observation is at or above the cutoff,
  # tsco() stops ("Stage 2 ... has 1 outcome level(s) with observations"),
  # by design: there is no stage-2 model to fit. The class's MLE is still
  # well defined, though -- stage 2 is degenerate with Pr(Y >= C) = 0 and
  # stage 1 is a PO model over the lower levels fitted to every observation --
  # and that is exactly what fxn_po() returns on these data (VGAM drops the
  # unobserved levels, align_prob() carries them at zero). So the fit is
  # delegated to fxn_po() rather than recorded as a fit failure, which keeps
  # the replicate in the denominator and scores T_n = Inf through the
  # zero-mass flag, as PO, CPPO and MR do on the same dataset. The joint test
  # reduces to the stage-1 test (1 df against the 2 or 1 + n_upper expected),
  # tagged as a df shortfall the way MR's is when a level is unobserved.
  # Happens when the top category is rare: about one dataset in 5000 at
  # n = 200 under the `rare` baseline, never under ECMO.
  method_label <- paste0("tsco_", sub("multinomial", "mr", stage1), sub("multinomial", "mr", stage2))
  if (!fit_obj$ok && any(grepl("has 1 outcome level\\(s\\) with observations", fit_obj$warnings))) {
    cutoff_index <- match(as.character(cutoff_level), levels_y)
    upper_levels <- levels_y[cutoff_index:length(levels_y)]
    stopifnot(all(!dat$Y %in% upper_levels))
    po <- fxn_po(dat, test_dat, levels_y)
    if (!isTRUE(po$fit_ok)) return(null_fit(c(fit_obj$warnings, po$warnings)))
    zm <- zero_mass_cells(dat, levels_y, class = "tsco", upper_levels = upper_levels, stage2 = stage2)
    df_full <- if (identical(stage2, "multinomial")) 1L + length(upper_levels) else 2L
    po$warnings <- c(
      fit_obj$warnings,
      sprintf("%s: no observations at or above cutoff %s; stage 2 is degenerate and the fit reduces to PO on the lower levels",
              method_label, cutoff_level),
      df_shortfall_tag(method_label, po$df, df_full),
      zero_mass_tag(method_label, zm, levels_y)
    )
    po$zero_mass <- any(zm)
    po$n_zero_mass_cells <- sum(zm)
    return(po)
  }

  if (!fit_obj$ok) {
    return(null_fit(fit_obj$warnings))
  }

  # Both stage fits must have converged (rms::orm `$fail`, or VGAM iterations
  # below the ceiling). See aux_functions/fit_converged.R.
  conv_tags <- c(
    convergence_failure_tag("tsco stage 1", fit_obj$fit$fit_stage1),
    convergence_failure_tag("tsco stage 2", fit_obj$fit$fit_stage2))
  if (length(conv_tags) > 0L) {
    return(null_fit(c(fit_obj$warnings, conv_tags)))
  }

  # When a declared level is unobserved, tsco() warns and fits over the observed
  # levels rather than erroring, so the replicate stays in the denominator.
  # `safe_fit` has already captured that warning; add the shared tag so every
  # method is greppable the same way (aux_functions/unobserved_levels.R).
  warnings <- c(
    fit_obj$warnings,
    unobserved_level_tag(
      # Match the harness's method labels: "multinomial" is reported as "mr".
      paste0("tsco_", sub("multinomial", "mr", stage1), sub("multinomial", "mr", stage2)),
      unobserved_levels(dat, levels_y)
    )
  )

  tst <- tsco_lrt(fit_obj$fit)

  p_hat <- tryCatch(
    align_prob(
      predict(fit_obj$fit, newdata = test_dat, type = "prob"),
      levels_y
    ),
    error = function(e) NA
  )

  # Zero mass (aux_functions/zero_mass.R). Stage 1 is PO over the lower
  # levels; stage 2 is over the collapsed outcome and inherits MR's rule when
  # multinomial with >= 2 upper levels, PO's one-sided rule otherwise. The
  # case that matters here: at C = "5" stage 2 is binary, and the top level
  # empty in one arm means that arm's stage-2 A coefficient has no finite MLE,
  # so Pr(Y = 5 | that arm, w) is zero for every w and p_hat is pushed there.
  # Common under a baseline with a rare top category (3-4% of n = 200
  # datasets when Pr(Y = 5 | A = 1) is about 0.035); never seen under ECMO.
  zm <- zero_mass_cells(dat, levels_y, class = "tsco",
                        upper_levels = fit_obj$fit$upper_levels,
                        stage2 = fit_obj$fit$stage2)
  if (any(zm) && is.matrix(p_hat)) {
    p_hat <- tryCatch(tsco_zero_mass_limit(fit_obj$fit, test_dat, zm, levels_y),
                      error = function(e) apply_zero_mass(p_hat, test_dat, zm, levels_y))
  }
  p_train <- tryCatch(
    align_prob(predict(fit_obj$fit, newdata = dat, type = "prob"), levels_y),
    error = function(e) NA)
  warnings <- c(warnings, zero_mass_tag(method_label, zm, levels_y))

  list(
    fit_ok = TRUE,
    p_hat = p_hat,
    stat = tst["stat"],
    df = tst["df"],
    p_value = tst["p"],
    warnings = warnings,
    zero_mass = any(zm),
    n_zero_mass_cells = sum(zm),
    min_train_prob = min_train_prob(p_train, dat, levels_y)
  )
}

fxn_tsco_pomr <- function(dat, test_dat, levels_y, cutoff_level) {
  fxn_tsco(dat, test_dat, levels_y, cutoff_level,
           stage1 = "po", stage2 = "multinomial")
}

fxn_tsco_popo <- function(dat, test_dat, levels_y, cutoff_level) {
  fxn_tsco(dat, test_dat, levels_y, cutoff_level,
           stage1 = "po", stage2 = "po")
}
