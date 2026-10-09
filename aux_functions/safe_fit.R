# Evaluates a model-fitting call so that neither a warning nor an error can
# interrupt the simulation loop.
#
# Returns a list with three elements:
#   fit       the fitted object, or a "fit_error" object if the call errored
#   warnings  every warning message the call raised, in order, plus -- when
#             the call errored -- the error message prefixed "error: ". The
#             method wrappers forward this vector to the `warnings` column of
#             the scores table, so the reason a replicate failed is always
#             recorded there rather than lost.
#   ok        TRUE unless the call errored
#
# Warnings are muffled here rather than printed, so with options(warn = 1) in
# run_sims.R the console shows only warnings raised outside a fitting call.

safe_fit <- function(expr) {
  warnings <- character()

  value <- withCallingHandlers(
    tryCatch(
      expr,
      error = function(e) {
        warnings <<- c(warnings, paste0("error: ", conditionMessage(e)))
        structure(
          list(error = conditionMessage(e)),
          class = "fit_error"
        )
      }
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  list(
    fit = value,
    warnings = warnings,
    ok = !inherits(value, "fit_error")
  )
}
