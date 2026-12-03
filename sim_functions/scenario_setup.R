# Builds `all_scenarios`, the full grid of simulation scenarios, and assigns
# each row a contiguous block of array_ids. One array_id == one output file.
#
# Inputs, all REQUIRED and normally set by run_sims.R's config block:
#   scenario_seq, n_seq, sims_per_scenario, reps_per_array
#
# There are deliberately no defaults. A default silently answers "how many
# arrays?" for a design that is not the one being run, and that number ends
# up in --array. To inspect a design from a bare shell, pass the four values:
#
#   Rscript -e 'scenario_seq <- c("null", "po_alt", "cppo_alt", "tsco_alt", "tsco_alt_stage2", "none_true");
#               n_seq <- c(200, 500, 1000); reps_per_array <- 200; sims_per_scenario <- 25 * reps_per_array;
#               source("sim_functions/scenario_setup.R"); total_num_arrays'
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(tibble)})

for (v in c("scenario_seq", "n_seq", "sims_per_scenario", "reps_per_array")) {
  if (!exists(v)) stop("scenario_setup.R needs `", v, "` to be defined first (see the header comment).")
}

stopifnot(sims_per_scenario %% reps_per_array == 0)

all_scenarios <-
  expand_grid(
    scenario = scenario_seq,
    n = n_seq,
    chunk = seq_len(sims_per_scenario / reps_per_array),
    stringsAsFactors = FALSE
  ) |>
  as_tibble() |>
  mutate(
    scenario_id = 1:n(),
    rep_start = (chunk - 1L) * reps_per_array + 1L,
    rep_end = chunk * reps_per_array,
    # One array per chunk. Kept in the `start_array_id`/`end_array_id` form so
    # that allocating several arrays to an expensive scenario later is a change
    # to `num_arrays` alone.
    num_arrays = 1,
    start_array_id = lag(1 + cumsum(num_arrays), 1, default = 1),
    end_array_id = cumsum(num_arrays)
  )

total_num_arrays <- max(all_scenarios$end_array_id)
