# Multinomial regression, baseline-category logits with Y = 1 as reference.

fxn_mr <- function(dat, test_dat, levels_y) {

  fit_full <- safe_fit(
    VGAM::vglm(Y ~ A + W, data = dat, family = VGAM::multinomial(refLevel = 1))
  )

  fit_red <- safe_fit(
    VGAM::vglm(Y ~ W, data = dat, family = VGAM::multinomial(refLevel = 1))
  )

  warnings <- c(fit_full$warnings, fit_red$warnings)

  if (!fit_full$ok || !fit_red$ok) {
    return(null_fit(warnings))
  }

  # A returned object is not necessarily a converged fit. Non-convergence is a
  # failure of the fitter and is reported as one (aux_functions/
  # fit_converged.R); it is rare at these sample sizes, so this guards an
  # unusual event rather than reshaping the denominator.
  conv_tags <- c(convergence_failure_tag("mr", fit_full$fit),
                 convergence_failure_tag("mr", fit_red$fit))
  if (length(conv_tags) > 0L) {
    return(null_fit(c(warnings, unique(conv_tags))))
  }

  tst <- vglm_lrt(fit_full$fit, fit_red$fit)

  # VGAM drops an unobserved outcome level silently, so the A test quietly
  # becomes a (K - 2)-df test of a different null. Tag both the cause and the
  # consequence; the df column then says which hypothesis was tested.
  warnings <- c(
    warnings,
    unobserved_level_tag("mr", unobserved_levels(dat, levels_y)),
    df_shortfall_tag("mr", tst["df"], length(levels_y) - 1L)
  )

  p_hat <- tryCatch(
    align_prob(
      VGAM::predictvglm(fit_full$fit, newdata = test_dat, type = "response"),
      levels_y
    ),
    error = function(e) NA
  )

  # Zero mass (aux_functions/zero_mass.R). Every non-baseline category has its
  # own A coefficient, so an empty (arm, category) training cell has no finite
  # MLE and VGAM stops short of the limit. p_hat is pushed to the limit --
  # flagged cells exactly zero -- so that KL is Inf where the class's own MLE
  # says it is, rather than a stopping-rule artifact.
  # The limit is taken on the log scale (mr_limit_probs): with the empty cell's
  # A coefficient run out to -26 the fit can also carry an extreme W slope, and
  # at the outer quadrature nodes the response-scale prediction puts
  # numerically ALL of a row's mass on the flagged category, so zeroing it on
  # the response scale would leave an all-zero row and an invalid p_hat.
  zm <- zero_mass_cells(dat, levels_y, class = "mr")
  if (any(zm) && is.matrix(p_hat)) {
    fit_cats <- fit_full$fit@extra$colnames.y          # the levels VGAM fitted, reference first
    eta <- tryCatch(VGAM::predictvglm(fit_full$fit, newdata = test_dat, type = "link"),
                    error = function(e) NULL)
    if (!is.null(eta) && length(fit_cats) == ncol(eta) + 1L) {
      p_obs <- mr_limit_probs(eta, fit_cats, zero_rows(zm[fit_cats, , drop = FALSE], test_dat, fit_cats))
      p_hat <- align_prob(p_obs, levels_y)              # globally absent levels come back as zero columns
    } else {
      p_hat <- apply_zero_mass(p_hat, test_dat, zm, levels_y)
    }
  }
  p_train <- tryCatch(align_prob(VGAM::fitted(fit_full$fit), levels_y), error = function(e) NA)
  warnings <- c(warnings, zero_mass_tag("mr", zm, levels_y))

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
