# Screens candidate control-arm baselines for the supplement's sensitivity
# analyses BEFORE any simulation is run, by computing the population
# fingerprint of each candidate: for every (DGM, model class), the
# approximation divergence A(M), the RPS at the projection, and the projected
# top-category risk difference Delta_5(M) next to the true Delta_5. All exact,
# by the same KL-projection machinery as build_A_table.R.
#
#   Rscript screen_baselines.R
#
# The eight DGMs keep their logit-scale effect sizes under every baseline; the
# baseline changes only the intercepts (and, for none_true, the treated-arm
# vector via the rule below). What the screen answers is which candidates make
# the classes behave DIFFERENTLY from the ECMO baseline, so that a supplement
# arm adds information rather than a second copy of the main results.
#
# DGM4 (none_true) under a new baseline: the ECMO version specifies the
# treated arm as a probability vector. The rule used here keeps the SAME
# per-category relative change -- p_treat_k proportional to
# p_control_k * exp(delta_k), with delta_k = log(ECMO treated / ECMO control)
# -- renormalized to sum to one. Under the ECMO baseline this reproduces the
# manuscript's vector exactly; under another baseline it is "the same
# multiplicative perturbation of each category", which is baseline-agnostic
# and keeps the DGM outside every model class considered.
#
# DGM3 (cppo_alt) uses cppo_b2_for(): b2 = -b1 subject to admissibility, which
# is the manuscript's -0.1 under ECMO and -0.5 under the other candidates. (An
# earlier version of this screen held b2 = -0.1 everywhere, under which DGM3
# collapses onto DGM2 for every non-ECMO baseline: 2nA(PO) <= 0.5 at n = 1000.)
#
# The two baselines chosen from this screen, `uniform` and `rare` (= rare2
# below), are now in BASELINES in true_probs.R and run as arrays 601-1200
# (uniform) and 1201-1800 (rare).
#
# Writes summaries/baseline_screen.{rds,csv} (one row per baseline x DGM x
# class) and prints the comparison tables.

suppressMessages({library(tsco); library(VGAM); library(dplyr); library(tidyr); library(tibble)})

levels_y <- as.character(0:5)
cutoff_level <- "5"
cutoff_level2 <- "4"
n_nodes <- 40L

source("sim_functions/score_method.R")
source("sim_functions/true_probs.R")
source("aux_functions/safe_fit.R")
source("aux_functions/align_prob.R")
source("aux_functions/vglm_helpers.R")
source("methods/cppo.R")
source("sim_functions/kl_projection.R")

## ---------------------------------------------------------------------------
## Candidates. Names are the labels the screen prints; the ECMO baseline is the
## reference every candidate is compared against.
## ---------------------------------------------------------------------------
baselines <- list(
  ecmo    = BASELINES$ecmo,                              # 0.27 0.06 0.06 0.11 0.03 0.47
  uniform = BASELINES$uniform,
  rare1   = c(0.20, 0.25, 0.25, 0.15, 0.08, 0.07),       # rare top, hump in the middle
  rare2   = BASELINES$rare,                              # rare top, monotone decreasing (CHOSEN)
  rare3   = c(0.15, 0.20, 0.25, 0.20, 0.12, 0.08)        # rare top, later hump
)
stopifnot(all(sapply(baselines, function(b) abs(sum(b) - 1) < 1e-12 && all(b > 0))))

dgms <- c("null", "po_alt", "cppo_alt", "none_true", "tsco_alt", "tsco_alt_stage1",
          "tsco_alt_stage2", "tsco_alt_wsign")
methods <- c("po", "cppo", "tsco_popo", "tsco_popo2", "tsco_pomr2", "mr")

## The eight DGMs with the baseline passed through. The baseline-specific rules
## (cppo_b2_for, none_true_treat) and the per-DGM effect sizes are the ones in
## sim_functions/true_probs.R; this wrapper only lets a candidate baseline that
## is not (yet) in BASELINES be screened.
true_prob_dgm <- function(dat, dgm, baseline, cutoff_level = "5") {
  switch(
    dgm,
    null            = true_prob_po(dat, b1 = 0, baseline = baseline),
    po_alt          = true_prob_po(dat, b1 = 0.5, baseline = baseline),
    cppo_alt        = true_prob_cppo(dat, b1 = 0.5, b2 = cppo_b2_for(baseline, b1 = 0.5),
                                     baseline = baseline),
    tsco_alt        = true_prob_tsco(dat, b1 = 0.5, b2 = 0.15, cutoff_level = cutoff_level,
                                     stage2 = "po", baseline = baseline),
    tsco_alt_stage2 = true_prob_tsco(dat, b1 = 0, b2 = 0.25, cutoff_level = cutoff_level,
                                     stage2 = "po", baseline = baseline),
    tsco_alt_stage1 = true_prob_tsco(dat, b1 = 0.5, b2 = 0, cutoff_level = cutoff_level,
                                     stage2 = "po", baseline = baseline),
    tsco_alt_wsign  = true_prob_tsco(dat, b1 = 0.5, b2 = 0.15, cutoff_level = cutoff_level,
                                     stage2 = "po", beta1_W = BETA_W / 2, beta2_W = -BETA_W / 2,
                                     baseline = baseline),
    none_true       = true_prob_vectors(dat, p_control = baseline,
                                        p_treat = none_true_treat(baseline)),
    stop("Unknown dgm: ", dgm)
  )
}

## Sanity: under the ECMO baseline this reproduces true_prob_scenario() exactly.
chk <- kl_quad_grid(n_nodes)[, c("A", "W")]
for (d in dgms) {
  stopifnot(max(abs(true_prob_dgm(chk, d, BASELINE_PROBS) -
                    true_prob_scenario(chk, d, cutoff_level = cutoff_level))) < 1e-12)
}

## Marginal risk difference for the top category from a probability matrix on
## the quadrature grid (same definition as marginal_risks() in score_method.R).
delta5 <- function(p, grid) {
  r <- marginal_risks(p, grid$wt, grid$A)
  unname(r["a1_k5"] - r["a0_k5"])
}

## ---------------------------------------------------------------------------
## The screen
## ---------------------------------------------------------------------------
fitters <- kl_fitters(levels_y, cutoff_level, cutoff_level2)
grid <- kl_quad_grid(n_nodes)

rows <- list()
for (b in names(baselines)) {
  cat(sprintf("\n== baseline %-8s %s   (CPPO b2 bound %.3f, b2 used %.2f)\n", b,
              paste(sprintf("%.3f", baselines[[b]]), collapse = " "),
              cppo_b2_bound(baselines[[b]]), cppo_b2_for(baselines[[b]])))
  for (d in dgms) {
    p_fn <- function(g) true_prob_dgm(g, d, baselines[[b]], cutoff_level)
    p_true <- p_fn(grid)
    true_d5 <- delta5(p_true, grid)
    # smallest expected cell count at n = 200 across (arm, category), a proxy
    # for how often fits will hit empty cells
    exp_cell <- sapply(0:1, function(a) {
      i <- grid$A == a
      200 * colSums(grid$wt[i] * p_true[i, , drop = FALSE])   # wt sums to 1/2 per arm
    })
    for (m in methods) {
      r <- kl_projection(d, m, levels_y, cutoff_level, n_nodes, fitters = fitters,
                         p_true_fn = p_fn, cutoff_level2 = cutoff_level2)
      rows[[length(rows) + 1]] <- tibble(
        baseline = b, dgm = d, method = m,
        approx_div = r$kl, rps_at_projection = r$rps,
        delta5_true = true_d5, delta5_proj = delta5(r$q_star, grid),
        min_expected_cell_n200 = min(exp_cell)
      )
    }
    cat(sprintf("   %-16s done\n", d))
  }
}
screen <- bind_rows(rows) %>%
  mutate(delta5_bias_pp = 100 * (delta5_proj - delta5_true),
         A_2n_at_1000 = 2000 * approx_div)

dir.create("summaries", showWarnings = FALSE)
saveRDS(screen, "summaries/baseline_screen.rds")
write.csv(screen, "summaries/baseline_screen.csv", row.names = FALSE)

## ---------------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------------
dgm_order <- dgms
method_order <- methods
fmt <- function(x, digits = 1) formatC(x, format = "f", digits = digits, width = 6)

cat("\n\n#### 2n A(M) at n = 1000 (the approximation bar in the divergence figure)\n")
for (b in names(baselines)) {
  cat(sprintf("\n-- %s\n", b))
  tab <- screen %>% filter(baseline == b) %>%
    select(dgm, method, A_2n_at_1000) %>%
    mutate(dgm = factor(dgm, dgm_order), method = factor(method, method_order)) %>%
    pivot_wider(names_from = method, values_from = A_2n_at_1000) %>% arrange(dgm)
  print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)
}

cat("\n\n#### true Delta_5 (pp) and the projection bias of PO, CPPO, PO|4|PO (pp)\n")
tab <- screen %>% filter(method %in% c("po", "cppo", "tsco_popo2")) %>%
  select(baseline, dgm, method, delta5_true, delta5_bias_pp) %>%
  mutate(dgm = factor(dgm, dgm_order)) %>%
  pivot_wider(names_from = method, values_from = delta5_bias_pp) %>%
  mutate(delta5_true = 100 * delta5_true) %>%
  arrange(baseline, dgm)
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

cat("\n\n#### smallest expected cell count at n = 200 (any arm x category)\n")
tab <- screen %>% distinct(baseline, dgm, min_expected_cell_n200) %>%
  mutate(dgm = factor(dgm, dgm_order)) %>%
  pivot_wider(names_from = baseline, values_from = min_expected_cell_n200) %>% arrange(dgm)
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

cat("\n\n#### fingerprint distance from ECMO: RMS difference in 2n A(M) at n = 1000 over the 8 x 6 cells,\n     and in PO's projection bias of Delta_5 (pp) over the 8 DGMs\n")
ref <- screen %>% filter(baseline == "ecmo") %>% select(dgm, method, A_ref = A_2n_at_1000, b_ref = delta5_bias_pp)
dist <- screen %>% filter(baseline != "ecmo") %>% left_join(ref, by = c("dgm", "method")) %>%
  group_by(baseline) %>%
  summarize(rms_dA = sqrt(mean((A_2n_at_1000 - A_ref)^2)),
            rms_dbias_po = sqrt(mean((delta5_bias_pp - b_ref)[method == "po"]^2)),
            .groups = "drop")
print(as.data.frame(dist), digits = 3, row.names = FALSE)
