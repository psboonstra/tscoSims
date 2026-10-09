# Draws one training dataset. Sourced (not called) from run_sims.R so that
# every object it creates stays visible in the workspace for interactive
# debugging.
#
# input (from the calling environment):
#   n             (scalar)    sample size for this replicate
#   scenario      (character) name of the data-generating mechanism
#   levels_y      (character) ordered outcome levels
#   cutoff_level  (character) cutoff of the TsCO data-generating mechanisms;
#                 passed explicitly so that it is the same cutoff
#                 eval_setup.R uses for the evaluation set
#
# output (left in the calling environment):
#   dat     (data.frame) columns A, W, Y
#   p_true  (matrix)     n x K true category probabilities for these rows

dat <- make_covariates(n)

p_true <- true_prob_scenario(dat, scenario, cutoff_level = cutoff_level)

dat$Y <- draw_ordinal(p_true, levels_y = levels_y)
