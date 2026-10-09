# The methods, as a named list of closures.
#
# Every method in this study has the same signature: it takes a training set
# and an evaluation set and returns the standardized list that score_method()
# consumes (see sim_functions/score_method.R for the fields). What differs
# between methods is which fxn_* in methods/*.R is called and which tuning
# arguments -- the outcome levels and, for TsCO, the cutoff -- are passed to
# it. Those arguments are bound here, once, so that the replicate loop in
# run_sims.R can call every method as `method_list[[name]](dat, test_dat)`
# without knowing anything about it.
#
# A method's name is its value in the `method` column of the scores table, so
# it has to identify the method completely, tuning included. Each entry can be
# called by hand at the console:
#
#     method_list <- build_method_list(levels_y, cutoff_level, cutoff_level2)
#     fit <- method_list$cppo(dat, test_dat)
#
# Adding a method is one line here plus its methods/*.R file; run_sims.R does
# not change.

# The main study's methods.
#
# `cutoff_level` is the paper's C, the first level of the UPPER partition, and
# is also the cutoff of the TsCO data-generating mechanisms. At the study's
# cutoff_level = "5" the upper partition holds a single level, so tsco_popo
# and tsco_pomr are the same model and run_sims.R runs only tsco_popo.
# `cutoff_level2`, when supplied, is a second cutoff at which TsCO is also
# fitted; with two or more levels in its upper partition the two stage-2
# families differ, giving tsco_popo2 and tsco_pomr2. The same names, with the
# same meaning, index the projection fitters in sim_functions/kl_projection.R.
#
# The arguments are forced so that an unsupplied one fails here, with a
# message naming it, rather than inside every later call to a closure.
build_method_list <- function(levels_y, cutoff_level, cutoff_level2 = NULL) {
  force(levels_y); force(cutoff_level); force(cutoff_level2)
  out <- list(
    po        = function(dat, test_dat) fxn_po(dat, test_dat, levels_y),
    mr        = function(dat, test_dat) fxn_mr(dat, test_dat, levels_y),
    cppo      = function(dat, test_dat) fxn_cppo(dat, test_dat, levels_y),
    tsco_popo = function(dat, test_dat) fxn_tsco_popo(dat, test_dat, levels_y, cutoff_level),
    tsco_pomr = function(dat, test_dat) fxn_tsco_pomr(dat, test_dat, levels_y, cutoff_level)
  )
  if (!is.null(cutoff_level2)) {
    out$tsco_popo2 <- function(dat, test_dat) fxn_tsco_popo(dat, test_dat, levels_y, cutoff_level2)
    out$tsco_pomr2 <- function(dat, test_dat) fxn_tsco_pomr(dat, test_dat, levels_y, cutoff_level2)
  }
  out
}


## ---------------------------------------------------------------------------
## Generators for the secondary studies
##
## Not used by the main study. They produce method lists in the same form as
## build_method_list() for designs that sweep a tuning parameter, so that the
## naming convention -- the name encodes the tuning -- lives in one place.
##
## `force()` matters in both. Without it every closure would capture the same
## loop variable and, because R's arguments are lazy, they would all end up
## using its final value.
## ---------------------------------------------------------------------------

# TsCO at several cutoffs: tsco_popo_C3, tsco_pomr_C3, ...
tsco_cutoff_methods <- function(levels_y, cutoffs, stage2 = c("po", "multinomial")) {
  out <- list()
  for (s2 in stage2) for (cc in cutoffs) {
    local({
      s2_ <- force(s2); cc_ <- force(cc)
      nm <- sprintf("tsco_po%s_C%s", if (s2_ == "po") "po" else "mr", cc_)
      out[[nm]] <<- function(dat, test_dat)
        fxn_tsco(dat, test_dat, levels_y, cc_, stage1 = "po", stage2 = s2_)
    })
  }
  out
}

# CPPO under several shapes of G: cppo_<name>.
#
# Note the constraint in methods/cppo.R: the constrained direct-ML fallback is
# only valid when G is the last-cutpoint indicator, and returns null_fit with a
# tag for any other G. A G sweep needs that path written first -- the
# admissible region has a different set of faces for each G, so the
# reparameterization does not transfer.
cppo_G_methods <- function(levels_y, G_list) {
  out <- list()
  for (nm in names(G_list)) {
    local({
      G_ <- force(G_list[[nm]])
      out[[paste0("cppo_", nm)]] <<- function(dat, test_dat)
        fxn_cppo(dat, test_dat, levels_y, G = G_)
    })
  }
  out
}


## ---------------------------------------------------------------------------
## Validation
##
## A misspelled entry in methods_seq must be an error up front, not a scores
## table that is silently missing a method.
## ---------------------------------------------------------------------------
check_methods_seq <- function(methods_seq, method_list) {
  unknown <- setdiff(methods_seq, names(method_list))
  if (length(unknown)) {
    stop("Unknown method(s) in methods_seq: ", paste(unknown, collapse = ", "),
         "\n  available: ", paste(names(method_list), collapse = ", "))
  }
  if (anyDuplicated(methods_seq)) {
    stop("methods_seq has duplicates: ",
         paste(unique(methods_seq[duplicated(methods_seq)]), collapse = ", "))
  }
  invisible(TRUE)
}
