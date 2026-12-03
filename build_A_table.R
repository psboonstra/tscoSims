# Builds summaries/A_approximation_error.{rds,csv}: the exact population
# approximation divergence A(M) of every model class under every scenario
# (`approx_div`), plus RPS and Brier evaluated at the same KL projection
# theta*_KL (`rps_at_projection`, `brier_at_projection`). Column names match
# the manuscript's T_n = A + E_n: total_div = approx_div + est_div. See
# sim_functions/kl_projection.R for what A(M) is and how it is computed.
#
#   Rscript build_A_table.R
#
# process_main_results.R joins this table on (scenario, method) to split each
# replicate's regret into approximation and estimation components, and it
# refuses to run without it. The table depends on the DGM (true_probs.R), the
# model classes (kl_projection.R's fitters, which must mirror methods/*.R), the
# cutoffs, the quadrature rule, and the installed tsco -- so it is stamped with
# the tsco build and must be regenerated whenever any of those change.
#
# The settings below must match run_sims.R, and `methods` must cover every
# method name that appears in the score files.

suppressMessages({library(tsco); library(VGAM); library(dplyr); library(tibble)})

levels_y <- as.character(0:5)
cutoff_level <- "5"          # must match run_sims.R
cutoff_level2 <- "4"         # must match run_sims.R
n_nodes <- 40L               # must match run_sims.R's n_eval_nodes
methods <- c("po", "mr", "cppo", "tsco_popo", "tsco_pomr", "tsco_popo2", "tsco_pomr2")

source("sim_functions/score_method.R")
source("sim_functions/true_probs.R")

# Every scenario under every baseline: the eight main-text scenarios (ECMO)
# and their sensitivity versions (see BASELINES in true_probs.R). Must cover
# every scenario in run_sims.R's scenario_seq.
scenarios <- unlist(lapply(names(BASELINES), scenario_names))
source("aux_functions/safe_fit.R")
source("aux_functions/align_prob.R")
source("aux_functions/vglm_helpers.R")
source("aux_functions/tsco_provenance.R")
source("methods/cppo.R")               # cppo_constraints, cppo_vglm_valid, cppo_vglm_slack
source("sim_functions/kl_projection.R")

cat(sprintf("A(M) by exact KL projection: %d scenarios x %d methods, cutoffs %s and %s, %d nodes\n",
            length(scenarios), length(methods), cutoff_level, cutoff_level2, n_nodes))

A_tab <- kl_projection_table(scenarios, methods, levels_y, cutoff_level, n_nodes,
                             verbose = TRUE, cutoff_level2 = cutoff_level2)

if (any(!is.finite(A_tab$approx_div))) {
  print(A_tab[!is.finite(A_tab$approx_div), ])
  stop("A(M) is not finite for the rows above.")
}

# Provenance: which tsco built the TsCO projections. Same three fields the
# score files carry, so process_main_results.R can check they agree.
prov <- tsco_provenance()
A_tab$cutoff_level <- cutoff_level
A_tab$cutoff_level2 <- cutoff_level2
A_tab$tsco_version <- prov$tsco_version
A_tab$tsco_commit <- prov$tsco_commit
A_tab$tsco_dirty <- prov$tsco_dirty
A_tab$built <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

dir.create("summaries", recursive = TRUE, showWarnings = FALSE)
saveRDS(A_tab, "summaries/A_approximation_error.rds")
write.csv(A_tab, "summaries/A_approximation_error.csv", row.names = FALSE)

cat(sprintf("\nwritten summaries/A_approximation_error.{rds,csv}  (tsco %s, commit %s%s)\n",
            prov$tsco_version, ifelse(is.na(prov$tsco_commit), "unrecorded", prov$tsco_commit),
            ifelse(isTRUE(prov$tsco_dirty), ", dirty tree", "")))
print(A_tab[, c("scenario", "method", "approx_div", "rps_at_projection")], digits = 4)
