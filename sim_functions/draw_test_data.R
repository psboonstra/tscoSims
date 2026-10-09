# Draws a Monte Carlo evaluation set for scoring predicted probabilities.
#
# NOT USED BY run_sims.R, which sources sim_functions/eval_setup.R instead;
# eval_setup.R's `eval_by = "mc"` branch does exactly what this file does.
# Kept as a self-contained way to draw such a set at the console.
#
# Drawn ONCE per array, outside the replicate loop, from a seed that depends
# only on `test_seed`. The covariates are therefore common to every replicate
# and every scenario, so differences in the accuracy metrics reflect the
# fitted models rather than the evaluation sample.
#
# input (from the calling environment):
#   n_test, scenario, test_seed, cutoff_level
#
# output (left in the calling environment):
#   test_dat     (data.frame) columns A, W
#   p_true_test  (matrix)     n_test x K true category probabilities

set.seed(test_seed)

test_dat <- make_covariates(n_test)

p_true_test <- true_prob_scenario(test_dat, scenario, cutoff_level = cutoff_level)
