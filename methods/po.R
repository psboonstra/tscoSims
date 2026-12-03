# Conventional proportional odds. The A effect is tested by a likelihood-ratio
# test against the model that omits A.

fxn_po <- function(dat, test_dat, levels_y) {

  fit_full <- safe_fit(
    VGAM::vglm(
      Y ~ A + W,
      data = dat,
      family = VGAM::cumulative(link = "logitlink", parallel = TRUE, reverse = FALSE)
    )
  )

  fit_red <- safe_fit(
    VGAM::vglm(
      Y ~ W,
      data = dat,
      family = VGAM::cumulative(link = "logitlink", parallel = TRUE, reverse = FALSE)
    )
  )

  warnings <- c(fit_full$warnings, fit_red$warnings)

  if (!fit_full$ok || !fit_red$ok) {
    return(null_fit(warnings))
  }

  # A returned object is not necessarily a converged fit. Non-convergence is a
  # failure of the fitter and is reported as one (aux_functions/
  # fit_converged.R); it is rare at these sample sizes, so this guards an
  # unusual event rather than reshaping the denominator.
  conv_tags <- c(convergence_failure_tag("po", fit_full$fit),
                 convergence_failure_tag("po", fit_red$fit))
  if (length(conv_tags) > 0L) {
    return(null_fit(c(warnings, unique(conv_tags))))
  }

  tst <- vglm_lrt(fit_full$fit, fit_red$fit)

  # PO keeps its single A coefficient when a level is unobserved, so df does not
  # move, but the fit is still conditional on the observed support.
  warnings <- c(
    warnings,
    unobserved_level_tag("po", unobserved_levels(dat, levels_y)),
    df_shortfall_tag("po", tst["df"], 1L)
  )

  p_hat <- tryCatch(
    align_prob(
      VGAM::predictvglm(fit_full$fit, newdata = test_dat, type = "response"),
      levels_y
    ),
    error = function(e) NA
  )

  # Zero mass (aux_functions/zero_mass.R): parallel cutpoints zero a category
  # when it is unobserved in both arms (align_prob() already carries such a
  # level at zero), or when an arm's observations all sit in the lowest or
  # the highest category, which sends the A coefficient to +/-Inf and zeroes
  # the far side in that arm -- negligible for K = 6 at these n, but applied
  # for consistency with the stages of the TsCO wrappers.
  zm <- zero_mass_cells(dat, levels_y, class = "po")
  p_hat <- apply_zero_mass(p_hat, test_dat, zm, levels_y)
  p_train <- tryCatch(align_prob(VGAM::fitted(fit_full$fit), levels_y), error = function(e) NA)
  warnings <- c(warnings, zero_mass_tag("po", zm, levels_y))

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
