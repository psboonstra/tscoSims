# tscoSims

Simulation study for the `tsco` package: proportional odds (PO), multinomial
regression (MR), constrained partial proportional odds (CPPO) and two-stage
conditional odds (TsCO) models compared on simulated ordinal outcomes, for
their tests of a treatment effect and the accuracy of their predicted
category probabilities.

## Layout

    run_sims.R                       top-level script: one array_id per run
    run_sims.txt                     SLURM submission script
    build_A_table.R                  exact approximation error A(M) per class
    process_main_results.R           aggregates out/*.csv into summaries/

    sim_functions/
      scenario_setup.R               builds `all_scenarios` and the array_id map
      true_probs.R                   true category probabilities per scenario
      check_dgm.R                    checks the DGMs against the manuscript
      draw_single_dataset.R          sourced: leaves `dat` and `p_true`
      eval_setup.R                   sourced: leaves `test_dat`, `p_true_test`, `eval_wt`
      method_setup.R                 the named list of methods run_sims.R loops over
      score_method.R                 every metric is defined here
      dataset_diagnostics.R          per-dataset sparsity columns
      kl_projection.R                population KL projections behind A(M)
      draw_test_data.R               Monte Carlo evaluation set (not used by run_sims.R)

    methods/                         one file per comparator, each `fxn_*`
      po.R  mr.R  cppo.R  tsco.R

    aux_functions/                   helpers shared by the methods
      safe_fit.R                     capture warnings and errors from a fitting call
      align_prob.R                   canonical column order for predicted probabilities
      vglm_helpers.R                 log-likelihood, rank and LRT for VGAM fits
      fit_converged.R                convergence checks per backend
      unobserved_levels.R            policy and tags for an unobserved outcome level
      zero_mass.R                    cells a class's MLE puts at exactly zero
      tsco_provenance.R              stamp and read the tsco commit

    verification/                    stand-alone checks and the Python harness

## Running

Interactively, to explore one array: open `run_sims.R`, leave
`my_computer = TRUE`, set `array_id_if_my_computer`, and run top to bottom.
Nothing is written to disk, a summary of the array prints at the end, and every
object (`dat`, `p_true`, `test_dat`, `curr_fit`, ...) stays in the workspace.
To step inside the loop, set `i` and `curr_method` by hand and run the lines
of the loop body.

On SLURM: set `my_computer = FALSE`, then `sbatch run_sims.txt`. Each array_id
writes `out/job<id>_scores.csv`. When all arrays finish, run
`build_A_table.R` (once per tsco build) and then `process_main_results.R`.

`sim_functions/scenario_setup.R` can be sourced on its own to inspect the
design grid without running anything.

## Conventions

- Every method is a function of `(dat, test_dat)` returning the list
  described at the top of `sim_functions/score_method.R`; a method's name
  in `method_setup.R` is its label in the output.
- A replicate that fails to fit stays in the output with `fit_ok = FALSE` and
  the reason in `warnings`; nothing is dropped.
- Outcome levels are labeled `"0"`..`"5"` as in the manuscript, and
  `cutoff_level` is the manuscript's C.
