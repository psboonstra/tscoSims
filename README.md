# tscoSims

Simulation study, and code for the data examples, for the manuscript "A Family
of Two-Stage Conditional Odds Models for Ordinal Outcomes" and the
[`tsco`](https://github.com/psboonstra/tsco) R package. Proportional odds (PO),
constrained partial proportional odds (CPPO), multinomial regression (MR) and
two-stage conditional odds (TsCO) models are fitted to simulated ordinal
outcomes and compared on four metrics: divergence from the true distribution
(split into approximation and estimation error), ranked probability score,
rejection rate of the test for a treatment effect, and bias of the estimated
treatment effect on the highest category.

## The design

A six-level outcome (labeled `"0"` to `"5"`), a binary treatment and a standard
normal covariate.

Eight data-generating mechanisms (DGMs). The code names are what every output
file carries:

| code name         | manuscript                           |
|-------------------|--------------------------------------|
| `null`            | DGM1: PO (null)                      |
| `po_alt`          | DGM2: PO                             |
| `cppo_alt`        | DGM3: CPPO                           |
| `none_true`       | DGM4: none                           |
| `tsco_alt`        | DGM5: TsCO                           |
| `tsco_alt_stage1` | DGM6: TsCO, lower only               |
| `tsco_alt_stage2` | DGM7: TsCO, upper only               |
| `tsco_alt_wsign`  | DGM8: TsCO, covariate reverses sign  |

Three control-arm baselines, defined in `BASELINES` in
`sim_functions/true_probs.R`. A scenario is a (DGM, baseline) pair, named
`<dgm>` under the first baseline and `<dgm>_<baseline>` under the other two:

| baseline  | control-arm probabilities            | used in                         |
|-----------|--------------------------------------|---------------------------------|
| `ecmo`    | 0.27, 0.06, 0.06, 0.11, 0.03, 0.47   | main text                       |
| `uniform` | 1/6 each                             | supplement                      |
| `rare`    | 0.30, 0.25, 0.20, 0.12, 0.08, 0.05   | supplement, called "decreasing" |

Six fitted models:

| code name    | manuscript |
|--------------|------------|
| `po`         | PO         |
| `cppo`       | CPPO       |
| `tsco_popo`  | PO\|5\|PO  |
| `tsco_popo2` | PO\|4\|PO  |
| `tsco_pomr2` | PO\|4\|MR  |
| `mr`         | MR         |

Sample sizes 200, 500 and 1000, with 5000 datasets per (scenario, sample size).
The work is split into 1800 arrays of 200 datasets each: arrays 1-600 are the
`ecmo` scenarios, 601-1200 `uniform`, 1201-1800 `rare`.

## Requirements

R 4.4 or later (required by `tsco`) and the packages `tsco`, `VGAM`, `dplyr`,
`tidyr`, `tibble` and `glue`; `ggplot2` and `scales` for the figures; `rms` for
one check in `cppo_data_examples/`. The results in the manuscript were produced
with `tsco` 0.2.0, commit `39eb740`. Every score file and the approximation
error table record the `tsco` commit they were produced with;
`process_main_results.R` stops if the score files come from more than one
build and warns if the table's build differs from theirs.

## Layout

    run_sims.R                       top-level script: one array_id per run
    run_sims.txt                     SLURM submission script
    build_A_table.R                  exact approximation error A(M) per model class and scenario
    process_main_results.R           aggregates out/job*_scores.csv into summaries/
    plot_results.R                   figures from summaries/, one baseline per run
    screen_baselines.R               population comparison of candidate baselines, used to
                                     choose the two in the supplement; needs no simulation output

    sim_functions/
      scenario_setup.R               builds `all_scenarios` and the array_id map
      true_probs.R                   baselines and true category probabilities per scenario
      check_dgm.R                    checks the DGMs against the manuscript's tables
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

    cppo_data_examples/              CPPO for the two data examples
      fit_cppo.R                     constrained maximum likelihood for CPPO, any number of levels
      check_fit_cppo.R               checks fit_cppo() against rms::orm and methods/cppo.R
      sim_hiv.R  hiv_fits.R          simulated data with the HIV example's margins, and the fits compared
      sim_study.R                    the comparison over 200 simulated datasets
      sim_study_summary.R            its tables (sim_study_summary.txt, from sim_study_results.rds)
      hiv_cppo_template.R            the same fits for the HIV data

    ecmodat/                         the preliminary ECMO data example
      analysis.R                     PO and PO|Death|PO
      analysis_cppo.R                CPPO
                                     (the data are not distributed)

    verification/                    stand-alone checks of the methods and an independent
                                     Python implementation; see verification/README.md

Generated, in the order they are produced:

    out/                             job<id>_scores.csv and job<id>_array_stats.csv, one pair per array
    summaries/                       A_approximation_error    A(M) by scenario and method (build_A_table.R)
                                     all_scores               every replicate, as read
                                     all_scores_decomposed    the same, with divergence split into A and E_n
                                     summary_results          rejection rates and accuracy by (scenario, n, method)
                                     decomposition_results    the divergence decomposition
                                     paired_results           every method against PO, within replicate
                                     risk_difference_results  bias of the treatment effect by outcome level
                                     risk_difference_paired   the same, against PO within replicate
                                     boundary_decomposition, score_diagnostics, design_sparsity
                                                              diagnostics for CPPO's tests and for sparse cells
    figures/                         divergence_decomposition, rps_paired, rejection_rate,
                                     risk_difference, dgm_true_probs, dgm_true_effects; .pdf and
                                     .png, with the suffix _uniform or _rare for the supplement

## Running the study

The header of `run_sims.R` has the full step-by-step instructions, including
how to install `tsco` so that its commit is recorded. In outline:

1. Install `tsco` on the cluster.
2. `Rscript build_A_table.R`, under that same `tsco` build. This writes
   `summaries/A_approximation_error.{rds,csv}`.
3. In `run_sims.R` set `my_computer = FALSE`. In `run_sims.txt` set the paths,
   account and e-mail address to your own and the array range to
   `--array=1-1800`. Clear `out/` of score files from any earlier run.
4. `sbatch run_sims.txt`. Each array writes `out/job<id>_scores.csv`; expect
   a few minutes per array at the smallest sample size.
5. `Rscript process_main_results.R`, once, when all arrays have finished.
6. Figures, one run per baseline:

       Rscript plot_results.R                                             # main text
       Rscript -e 'plot_baseline <- "uniform"; source("plot_results.R")'  # supplement
       Rscript -e 'plot_baseline <- "rare"; source("plot_results.R")'     # supplement

   Setting `output_target <- "slides"` first renders the same figures for a
   16:9 screen into `figures/slides/`.

Results are reproducible given the `tsco` build: each dataset's seed is
`master_seed + 100000 * array_id + replicate`, with `master_seed` set in
`run_sims.R`.

Interactively, to explore one array: open `run_sims.R`, set
`my_computer = TRUE` and `array_id_if_my_computer`, and run top to bottom.
Nothing is written to disk, a summary of the array prints at the end, and every
object (`dat`, `p_true`, `test_dat`, `curr_fit`, ...) stays in the workspace.
To step inside the loop, set `i` and `curr_method` by hand and run the lines
of the loop body.

To see the design grid without running anything, run `run_sims.R` from the top
through the line that sources `sim_functions/scenario_setup.R`; it prints the
number of arrays and leaves `all_scenarios` in the workspace.
`source("sim_functions/true_probs.R"); source("sim_functions/check_dgm.R")`
checks the DGMs after any change to them.

## Conventions

- Every method is a function of `(dat, test_dat)` returning the list
  described at the top of `sim_functions/score_method.R`; a method's name
  in `method_setup.R` is its label in the output.
- A replicate that fails to fit stays in the output with `fit_ok = FALSE` and
  the reason in `warnings`; nothing is dropped.
- Outcome levels are labeled `"0"`..`"5"` as in the manuscript, and
  `cutoff_level` is the manuscript's C, the first level of the upper
  partition.
- Accuracy metrics are computed exactly, by quadrature over the covariate
  distribution, rather than on a random test set.
