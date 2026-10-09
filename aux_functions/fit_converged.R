# Did the backend converge? `safe_fit()` only distinguishes a thrown error from
# a returned object, and every backend here will happily return an object
# whose optimizer gave up. This asks each one the question it can answer:
#
#   rms::orm     `$fail`: TRUE when the Newton iterations failed.
#   VGAM::vglm   `@iter < @control$maxit`: IRLS stopped before the ceiling.
#                Also requires a finite log-likelihood, because a fit that
#                overshoots reports NaN there.
#   tsco         both stage fits, whichever backend each used.
#
# Returns TRUE, FALSE, or NA. NA means "this is not a class I know how to
# assess" and the method wrappers treat it as a FAILURE with a message naming
# the class (fail-closed): a backend change upstream must surface as a visible
# failure, not silently switch convergence checking off.

fit_converged <- function(fit) {
  if (inherits(fit, "tsco")) {
    return(fit_converged(fit$fit_stage1) && fit_converged(fit$fit_stage2))
  }

  if (inherits(fit, "orm")) {
    return(!isTRUE(fit$fail))
  }

  if (inherits(fit, "vglm")) {
    iter_ok <- tryCatch(
      is.null(fit@control$maxit) || fit@iter < fit@control$maxit,
      error = function(e) TRUE
    )
    ll <- tryCatch(as.numeric(fit@criterion["loglikelihood"]), error = function(e) NA_real_)
    return(isTRUE(iter_ok) && length(ll) == 1L && is.finite(ll))
  }

  NA
}

# The wrapper-side rule. Returns character(0) when the fit is acceptable, or
# the tag to attach to a `null_fit()` otherwise.
convergence_failure_tag <- function(method, fit) {
  cv <- fit_converged(fit)
  if (isTRUE(cv)) return(character())
  if (is.na(cv)) {
    return(sprintf("%s: convergence could not be assessed for an object of class %s",
                   method, class(fit)[1]))
  }
  sprintf("%s: fit did not converge", method)
}
