# run_sims.R -- the simulation study for the tsco package, one array at a time.
#
# The study crosses data-generating scenarios with sample sizes, draws many
# datasets from each (scenario, n) cell, fits every competing method to each
# dataset, and scores the fits against the known truth. The work is split into
# "arrays": one array_id is one (scenario, n, block of replicates) and produces
# one output file, so that a SLURM job array can run the whole design in
# parallel and a single array can be stepped through interactively.
#
# Reading order for the pieces this script sources:
#   sim_functions/scenario_setup.R    the design grid and the array_id map
#   sim_functions/true_probs.R        the data-generating mechanisms
#   sim_functions/draw_single_dataset.R  one training dataset (sourced in the loop)
#   sim_functions/eval_setup.R        the evaluation set the fits are scored on
#   sim_functions/method_setup.R      the list of methods run_sims.R iterates over
#   methods/*.R                       one fitting function per method
#   sim_functions/score_method.R      every reported metric
#   aux_functions/*.R                 shared helpers used by the methods
#
# The script is flat and runs top to bottom. Interactively, run it down to the
# replicate loop, then set `i` and `curr_method` by hand and run the lines
# inside the loop; every object (dat, p_true, test_dat, curr_fit, ...) stays in
# the workspace.
#
# RUNNING ON SLURM, step by step. Steps 1-4 are done once per tsco build on
# the login node, from an R session started in this directory; step 5 is
# the submission.
#
#  1. Fill in your details in run_sims_generic.txt and save as run_sims.txt.
#  
#  2. Make sure a personal R library exists and that R knows about it. R reads
#     its list of library folders ONCE, at startup, and includes
#     R_LIBS_USER only if that folder already exists -- so create it, then
#     restart R:
#
#         lib <- Sys.getenv("R_LIBS_USER")
#         dir.create(lib, recursive = TRUE, showWarnings = FALSE)
#         # quit and restart R here
#         lib %in% .libPaths()                # must be TRUE before going on
#
#     If R_LIBS_USER is empty or you want a different folder, choose one,
#     create it, and set R_LIBS_USER=<that folder> in ~/.Renviron AND export
#     it in run_sims.txt (Rscript --vanilla ignores ~/.Renviron).
#
#  3. Install the tsco package that this run should use. Either route records
#     the git commit in the score files (see aux_functions/tsco_provenance.R):
#
#         remotes::install_github("<user>/tsco")              # from GitHub
#     or
#         source("aux_functions/tsco_provenance.R")
#         install_tsco_stamped("/path/to/tsco", lib = lib)    # from a local
#                                                             # clone; commit
#                                                             # first so the
#                                                             # tree is clean
#
#     Check it, the same way a compute node will load it:
#
#         Rscript --vanilla -e 'library(tsco); packageDescription("tsco")[c("RemoteSha", "Config/tsco/commit", "Config/tsco/dirty")]'
#
#     One of the two commit fields must be non-NULL; Config/tsco/dirty, if
#     present, must be false.
#
#  4. Build the approximation-error table under that same tsco build:
#
#         Rscript build_A_table.R
#
#     It writes summaries/A_approximation_error.{rds,csv}, stamped with the
#     commit, and must cover every method in `methods_seq` below.
#
#  5. Set the design in the config block below: my_computer = FALSE,
#     scenario_seq / n_seq / sims_per_scenario / reps_per_array /
#     methods_seq. The number of arrays is
#
#         length(scenario_seq) * length(n_seq) * sims_per_scenario / reps_per_array
#
#     (8 * 3 * 25 = 600 for the main-text scenarios; 24 * 3 * 25 = 1800 with
#     the two sensitivity baselines: uniform is arrays 601-1200, rare is
#     1201-1800).
#     To have R confirm it, run this file from the top down through the line
#     source("sim_functions/scenario_setup.R"); it prints the count. Put
#     that number in `--array=1-N` in run_sims.txt. (scenario_setup.R has no
#     defaults of its own and stops if sourced without the four inputs.)
#     Every array beyond N fails at the stopifnot() below, and
#     --mail-type=FAIL sends one email per failure. Clear out/ of score files
#     from any earlier run: process_main_results.R reads every
#     out/job*_scores.csv it finds.
#
#  6. Submit and watch:
#
#         sbatch run_sims.txt
#         squeue -u $USER
#
#     Each array writes out/job<id>_scores.csv and out/job<id>_array_stats.csv;
#     stdout/stderr go to out/<jobid>_<id>.out and .err. Expect a few
#     minutes per array at n = 200 with 200 replicates and six methods.
#
#  7. When all arrays have finished:
#
#         Rscript process_main_results.R
#
#     It stops on duplicate (scenario, n, seed, method) records, on score
#     files from more than one tsco build, and on any method missing from the
#     A table; it warns if the A table's tsco commit differs from the score
#     files'. Summary tables land in summaries/.

## ----message = F, warning = F----
library(tsco)
library(VGAM)
library(dplyr)
library(tidyr)
library(tibble)
library(glue)


## -----------------------------
# Set my_computer = TRUE to step through a single array interactively. Set it
# to FALSE for SLURM: array_id then comes from the job array, and results are
# written to disk.
my_computer = FALSE
array_id_if_my_computer = 1


## -----------------------------
if (my_computer) {
  array_id = array_id_if_my_computer
} else {
  array_id = as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
}

# The design. `scenario_seq` and `n_seq` define the (scenario, n) cells; `sims_per_scenario` is the number
# of independent datasets per cell and `reps_per_array` how many of those one
# array_id handles, so each cell occupies sims_per_scenario / reps_per_array
# consecutive array_ids. `methods_seq` names the methods to run, in order,
# from the list built by build_method_list() below.
# Order matters: scenario_setup.R assigns array_ids in this order, so a new
# scenario is APPENDED, which leaves every existing array_id (and seed) alone
# and lets the new scenarios run as the arrays past the old total.
# Arrays 1-600: the eight main-text scenarios (ECMO baseline). Arrays 601-1200
# (uniform) and 1201-1800 (rare): the same eight DGMs under the two sensitivity
# baselines of the supplement, 600 arrays per baseline, named
# "<dgm>_<baseline>" (sim_functions/true_probs.R, BASELINES). Literal
# names here because true_probs.R is sourced after scenario_setup.R; the
# stopifnot() below true_probs.R checks that every name parses.
scenario_seq = c("null", "po_alt", "cppo_alt", "tsco_alt", "tsco_alt_stage2", "none_true",
                 "tsco_alt_stage1", "tsco_alt_wsign",
                 "null_uniform", "po_alt_uniform", "cppo_alt_uniform", "tsco_alt_uniform",
                 "tsco_alt_stage2_uniform", "none_true_uniform", "tsco_alt_stage1_uniform",
                 "tsco_alt_wsign_uniform",
                 "null_rare", "po_alt_rare", "cppo_alt_rare", "tsco_alt_rare",
                 "tsco_alt_stage2_rare", "none_true_rare", "tsco_alt_stage1_rare",
                 "tsco_alt_wsign_rare")
methods_seq = c("po", "mr", "cppo", "tsco_popo", "tsco_popo2", "tsco_pomr2")
n_seq = c(200, 500, 1000)
reps_per_array = 200
sims_per_scenario = reps_per_array * 25

# Outcome levels are labeled 0..5 to match the manuscript. `cutoff_level` is
# the paper's C, the first level of the UPPER partition of a TsCO model, and it
# plays two roles: it is the cutoff of the TsCO data-generating mechanisms
# (scenarios tsco_alt and tsco_alt_stage2) and the cutoff at which the primary
# TsCO method, tsco_popo, is fitted. At C = "5" the upper partition holds a
# single level, so a PO and a multinomial stage 2 are the SAME model there
# (the manuscript's P O|5|M R); that is why only tsco_popo, and not its twin
# tsco_pomr, is in methods_seq.
#
# `cutoff_level2` is a second, smaller cutoff at which TsCO is also fitted
# (methods tsco_popo2 and tsco_pomr2). With two levels in the upper partition
# the two stage-2 families differ, and neither coincides with the C = 5 model
# that generated the tsco_alt scenarios, so these methods show what a TsCO
# analysis at a cutoff other than the generating one does.
levels_y = as.character(0:5)
cutoff_level = "5"
cutoff_level2 = "4"
# Where the accuracy metrics are evaluated. "grid" integrates the covariate
# distribution exactly by quadrature; "mc" averages over a random test set and
# is kept for cross-checking (see sim_functions/eval_setup.R).
eval_by = "grid"
n_eval_nodes = 40
n_test = 20000        # only used when eval_by = "mc"
master_seed = 20260710
alpha = 0.05

# Helpful to print warnings when they occur for debugging
options(warn = 1)


## -----------------------------
source("sim_functions/scenario_setup.R")
cat(glue("design: {nrow(all_scenarios)} (scenario, n, chunk) cells, ",
         "{total_num_arrays} arrays -> run_sims.txt needs --array=1-{total_num_arrays}\n\n"))
source("sim_functions/score_method.R")
source("sim_functions/method_setup.R")
source("sim_functions/dataset_diagnostics.R")
source("sim_functions/kl_projection.R")
source("sim_functions/true_probs.R")
invisible(scenario_parts(scenario_seq))   # every scenario name must be a known (dgm, baseline)
if (my_computer) source("sim_functions/check_dgm.R")
source("aux_functions/safe_fit.R")
source("aux_functions/align_prob.R")
source("aux_functions/vglm_helpers.R")
source("aux_functions/unobserved_levels.R")
source("aux_functions/fit_converged.R")
source("aux_functions/zero_mass.R")
source("aux_functions/tsco_provenance.R")

source("methods/po.R")
source("methods/mr.R")
source("methods/cppo.R")
source("methods/tsco.R")

# The methods, as a named list of closures with the common signature
# function(dat, test_dat). `methods_seq` selects from it and fixes the order.
# Every argument a method needs beyond the data (levels_y and the cutoffs) is
# bound here, once, so the loop below calls every method the same way.
method_list <- build_method_list(levels_y, cutoff_level, cutoff_level2)
check_methods_seq(methods_seq, method_list)

stopifnot(array_id >= 1, array_id <= total_num_arrays)

## -----------------------------
curr_row <-
  all_scenarios |>
  filter(array_id >= start_array_id,
         array_id <= end_array_id)

curr_scenario_id <- curr_row |> pull(scenario_id)
scenario <- curr_row |> pull(scenario)
n <- curr_row |> pull(n)


## -----------------------------
# One seed per replicate, spaced far enough apart that no two arrays collide.
rep_ids <- (curr_row |> pull(rep_start)):(curr_row |> pull(rep_end))
n_sim <- length(rep_ids)
data_seeds <- master_seed + array_id * 100000L + rep_ids


## -----------------------------
# The evaluation set. With eval_by = "grid" this is a deterministic quadrature
# grid, so it carries no sampling error and is identical across arrays.
test_seed <- master_seed + 999
source("sim_functions/eval_setup.R")


## -----------------------------
i = 1
all_scores = NULL
array_id_stats <-
  curr_row |>
  mutate(array_id = array_id,
         n_sim_this_array_id = n_sim,
         total_runtime_secs = NA)


## -----------------------------
begin <- Sys.time()
for (i in 1:n_sim) {

  set.seed(data_seeds[i])
  source("sim_functions/draw_single_dataset.R")

  # Sparsity of THIS dataset, recorded once and attached to every method's row.
  # Empty cells drive the finite-sample behavior and the rate is scenario
  # specific -- about two thirds of cppo_alt draws at n = 200 have an empty
  # exposed-arm departure cell. See sim_functions/dataset_diagnostics.R.
  curr_diag <- dataset_diagnostics(dat, levels_y)
  cat(glue("scenario = {scenario}, n = {n}, array_id = {array_id}; i/n_sim = {i}/{n_sim}; seed = {data_seeds[i]}\n\n"))

  for (curr_method in methods_seq) {

    begin2 <- Sys.time()
    curr_fit <- method_list[[curr_method]](dat, test_dat)
    curr_run_time <- as.numeric(difftime(Sys.time(), begin2, units = "secs"))

    all_scores <-
      bind_rows(all_scores,
                bind_cols(method = curr_method,
                          score_method(curr_fit, p_true_test, alpha, wt = eval_wt, arm = test_dat$A),
                          curr_diag,
                          run_time = curr_run_time,
                          sim_num = i,
                          data_seed = data_seeds[i]))
    # Removed so that a method whose call fails outright cannot be scored
    # under the next method's name.
    rm(curr_fit, curr_run_time)
  }
}

array_id_stats <-
  array_id_stats |>
  mutate(total_runtime_secs = as.numeric(difftime(Sys.time(), begin, units = "secs")))


## -----------------------------
# Provenance of the tsco build that produced these numbers. Read once, not per
# replicate, and attached to every row so a score file is self-describing after
# it leaves this machine. See aux_functions/tsco_provenance.R for why the
# version string alone is not enough and why the commit has to be stamped at
# install time.
tsco_prov <- tsco_provenance()

if (is.na(tsco_prov$tsco_commit)) {
  warning("tsco was installed without a recorded commit; ",
          "results will not identify the source. See install_tsco_stamped().",
          call. = FALSE)
} else if (isTRUE(tsco_prov$tsco_dirty)) {
  warning(glue("tsco was installed from a MODIFIED working tree at ",
               "{tsco_prov$tsco_commit}; the commit alone does not identify it."),
          call. = FALSE)
}


## -----------------------------
all_scores <-
  all_scores |>
  mutate(scenario = scenario,
         n = n,
         array_id = array_id,
         scenario_id = curr_scenario_id,
         tsco_version = tsco_prov$tsco_version,
         tsco_commit = tsco_prov$tsco_commit,
         tsco_dirty = tsco_prov$tsco_dirty) |>
  select(array_id, scenario_id, scenario, n, sim_num, data_seed,
         method, everything())


## -----------------------------
if (!my_computer) {
  dir.create("out", recursive = TRUE, showWarnings = FALSE)

  write.csv(all_scores,
            file = glue("out/job{array_id}_scores.csv"),
            row.names = FALSE)

  write.csv(array_id_stats,
            file = glue("out/job{array_id}_array_stats.csv"),
            row.names = FALSE)
}


## -----------------------------
if (my_computer) {
  all_scores |>
    group_by(method, test) |>
    summarize(n_fit_ok = sum(fit_ok),
              n_pred_ok = sum(pred_ok),
              p_reject = mean(reject),
              p_no_test = mean(!test_ok),
              mean_rps = mean(rps[pred_ok]),
              mean_brier = mean(brier[pred_ok]),
              median_total_div = median(total_div[pred_ok]),
              mean_run_time = mean(run_time))
}
