# Shared policy for a declared outcome level with no observations.
#
# A level that is declared in `levels_y` but absent from a simulated dataset
# is handled the same way by every method: fit over the observed support,
# carry the absent level at zero mass (aux_functions/align_prob.R), keep the
# replicate in the denominator, tag it with a message naming the level, and
# let the recorded `df` say which hypothesis was actually tested.
#
# The tag matters because the backends react differently on their own: VGAM
# silently drops the level, so `mr` would otherwise report a clean test with
# one fewer degree of freedom -- a test of a different null; tsco warns and
# fits over the observed levels; the direct CPPO fitter keeps all K levels and
# treats the empty one as a boundary case. The common tag format below makes
# all of these greppable the same way in the `warnings` column.

#' Declared outcome levels with no observations in `dat`.
unobserved_levels <- function(dat, levels_y) {
  counts <- tabulate(match(as.character(dat$Y), levels_y), length(levels_y))
  levels_y[counts == 0L]
}

#' Tag naming the unobserved levels, in the shared format.
#'
#' @param method Short method name, used as the tag prefix.
#' @param missing Character vector of unobserved level labels.
#' @param extra Optional clause appended after a semicolon.
unobserved_level_tag <- function(method, missing, extra = NULL) {
  if (length(missing) == 0L) {
    return(character())
  }

  msg <- sprintf(
    "%s: outcome level(s) %s unobserved; estimates and test are conditional on the observed support",
    method, paste(missing, collapse = ", ")
  )

  if (!is.null(extra)) msg <- paste0(msg, "; ", extra)

  msg
}

#' Tag when a test lost degrees of freedom relative to full outcome support.
#'
#' Derived from the fitted df rather than assumed, so it catches any cause, not
#' only an unobserved level.
df_shortfall_tag <- function(method, df_actual, df_full) {
  if (!is.finite(df_actual) || !is.finite(df_full) || df_actual >= df_full) {
    return(character())
  }

  sprintf(
    "%s: df = %g, not the %g expected under full outcome support -- a different null is being tested",
    method, df_actual, df_full
  )
}
