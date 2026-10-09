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

  # Zero mass (aux_functions/zero_mass.R). Stage 1 is PO, so only a globally
  # absent level -- which the package already carries at zero. Stage 2 over
  # the upper levels inherits MR's separation when it is multinomial and there
  # is more than one upper level; then an empty (arm, upper level) cell has no
  # finite MLE and p_hat is pushed to the limit. At C = "5" the upper
  # partition is one level and only global absence applies.
  zm <- zero_mass_cells(dat, levels_y, class = "tsco",
                        upper_levels = fit_obj$fit$upper_levels,
                        stage2 = fit_obj$fit$stage2)
  p_hat <- apply_zero_mass(p_hat, test_dat, zm, levels_y)
  p_train <- tryCatch(
    align_prob(predict(fit_obj$fit, newdata = dat, type = "prob"), levels_y),
    error = function(e) NA)
  method_label <- paste0("tsco_", sub("multinomial", "mr", stage1), sub("multinomial", "mr", stage2))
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
