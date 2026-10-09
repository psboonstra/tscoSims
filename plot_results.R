# plot_results.R -- figures from the summary tables that process_main_results.R
# writes under summaries/. Run locally, after those tables have been
# downloaded:
#
#     Rscript plot_results.R
#
# Every figure is written to figures/ as .pdf (for the manuscript) and .png
# (for quick viewing). ggplot2 throughout; shared labels, palette and theme are
# defined once at the top so that every figure names the same model the same
# way.
#
# Figures:
#   divergence_decomposition   2n * T_n(M) = 2n * A(M) + 2n * E_n(M), stacked per
#                              model and sample size, one panel per DGM
#   rps_paired                 expected RPS relative to PO, paired within replicate
#   rejection_rate             P(reject) of each model's primary test
#   risk_difference            bias of the estimated treatment effect on the
#                              probability of the top category (needs a run
#                              that stored marginal risks)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
})

dir.create("figures", showWarnings = FALSE)


## ---------------------------------------------------------------------------
## Shared labels, order, palette, theme
## ---------------------------------------------------------------------------

# Scenarios in the manuscript's DGM order, with its labels. The code names are
# what the summary tables carry.
scenario_levels <- c("null", "po_alt", "cppo_alt", "tsco_alt", "tsco_alt_stage2", "none_true")
scenario_labels <- c(
  null            = "DGM1: PO (null)",
  po_alt          = "DGM2: PO",
  cppo_alt        = "DGM3: CPPO",
  tsco_alt        = "DGM4: TsCO",
  tsco_alt_stage2 = "DGM5: TsCO (stage 2)",
  none_true       = "DGM6: none"
)

# Methods in order of parameter count, with the manuscript's M1|C|M2 names.
# tsco_pomr (C = 5) is the same model as tsco_popo and is not run.
method_levels <- c("po", "cppo", "tsco_popo", "tsco_popo2", "tsco_pomr2", "mr")
method_labels <- c(
  po         = "PO",
  cppo       = "CPPO",
  tsco_popo  = "PO|5|PO",
  tsco_popo2 = "PO|4|PO",
  tsco_pomr2 = "PO|4|MR",
  mr         = "MR"
)

# Okabe-Ito, color-blind safe; the yellow is left out because it is faint on
# white. One color per model, used identically in every figure.
method_colors <- c(
  "PO"      = "#0072B2",
  "CPPO"    = "#D55E00",
  "PO|5|PO" = "#E69F00",
  "PO|4|PO" = "#CC79A7",
  "PO|4|MR" = "#56B4E9",
  "MR"      = "#009E73"
)

relabel <- function(d) {
  d %>%
    mutate(
      scenario = factor(scenario_labels[scenario], levels = scenario_labels),
      method   = factor(method_labels[method], levels = method_labels),
      n_f      = factor(n, levels = sort(unique(n)))
    )
}

theme_sims <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background   = element_rect(fill = "grey95", color = NA),
      strip.text         = element_text(face = "bold", hjust = 0),
      legend.position    = "bottom",
      legend.box         = "vertical",
      legend.margin      = margin(0, 0, 0, 0),
      legend.spacing.y   = unit(0, "pt")
    )
}

save_figure <- function(p, name, width = 7.5, height = 5.2) {
  ggsave(file.path("figures", paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
  # type = "cairo" so that the multiplication sign in the labels renders.
  ggsave(file.path("figures", paste0(name, ".png")), p, width = width, height = height, dpi = 200,
         device = png, type = "cairo")
  invisible(p)
}


## ---------------------------------------------------------------------------
## Figure: divergence decomposition, n * T_n = n * A + n * E_n
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. For each (DGM, n, model) one bar of height 2n * T_n(M),
# split into the approximation part 2n * A(M) (solid, exact, no Monte Carlo
# error) at the bottom and the estimation part 2n * E_n(M) (light) on top. The
# error bar is +/- 1.96 MCSE of the estimation part, which is the whole MC
# error of the total since A is a constant.
#
# WHY TIMES 2n. A(M) is fixed while E_n(M) is O(1/n): on the raw scale the
# bars at n = 1000 are a tenth the height of those at n = 200 and the model
# differences are invisible. Scaling by n makes the estimation part flat in n;
# the factor 2 puts it at the parameter count d_M where the class contains
# the truth, since E[n * E_n] -> (1/2) tr(J H^-1) = d_M / 2 there (and some
# other constant under misspecification). So the light segments read as
# parameter counts -- PO 7, CPPO 8, PO|5|PO 9, PO|4|PO 9, PO|4|MR 11, MR 15
# -- and the approximation part grows linearly, so a panel shows the
# approximation error overtaking the estimation error as n grows, which is
# what the decomposition is for.
#
# INFINITE DIVERGENCE. A model class whose MLE puts zero probability on a
# category with positive true probability has T_n = Inf; this happens by
# construction for CPPO, MR and PO|4|MR when the exposed arm has an empty
# cell (60% of DGM3 draws at n = 200). The estimation part plotted is the
# mean over the FINITE replicates, so it is conditional, and the fraction of
# infinite replicates is printed above the bar wherever it is at least 1%
# (below that it is one replicate in 200 and the label would only clutter).
# A bar with "60%" above it is a different object from one without.

decomp <- readRDS("summaries/decomposition_results.rds")

dodge_w <- 0.85

div_dat <-
  decomp %>%
  relabel() %>%
  transmute(
    scenario, n, n_f, method,
    nA     = 2 * n * approx_div,
    nE     = 2 * n * mean_est_div_finite,
    total  = nA + nE,
    mcse   = 2 * n * est_div_mcse,
    lower  = total - 1.96 * mcse,
    upper  = total + 1.96 * mcse,
    frac_inf = frac_div_infinite,
    inf_label = ifelse(frac_inf >= 0.01, sprintf("%.0f%%", 100 * frac_inf), "")
  )

# n * A below ~0.01 is a correctly specified class (A is 1e-17 numerically);
# such a slice would be invisible anyway, so nothing needs clamping.

p_div <-
  ggplot(div_dat, aes(x = n_f, group = method)) +
  # Estimation part: the full bar, light. Drawn first so that the solid
  # approximation bar overlays its bottom. ggplot2 cannot stack and dodge in
  # one layer, so the "stack" is two dodged layers at the same x.
  geom_col(aes(y = total, fill = method, alpha = "est"),
           position = position_dodge(width = dodge_w), width = dodge_w) +
  geom_col(aes(y = nA, fill = method, alpha = "approx"),
           position = position_dodge(width = dodge_w), width = dodge_w) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                position = position_dodge(width = dodge_w), width = 0.25,
                linewidth = 0.3, color = "grey20") +
  geom_text(aes(y = upper, label = inf_label),
            position = position_dodge(width = dodge_w),
            angle = 90, hjust = -0.15, size = 2.2, color = "grey20") +
  facet_wrap(~ scenario, ncol = 3) +
  scale_fill_manual(values = method_colors, name = "Model") +
  scale_alpha_manual(values = c(approx = 1, est = 0.4), breaks = c("approx", "est"),
                     labels = c(expression("Approximation, " * 2 * n %*% A(M)),
                                expression("Estimation, " * 2 * n %*% E[n](M))),
                     name = "Component") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    x = "Sample size n",
    y = expression(2 * n %*% "divergence,  " * 2 * n %*% T[n](M) == 2 * n %*% A(M) + 2 * n %*% E[n](M))
  ) +
  guides(fill  = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = 1)),
         alpha = guide_legend(order = 2, nrow = 1,
                              override.aes = list(fill = "grey40"))) +
  theme_sims()

save_figure(p_div, "divergence_decomposition")

cat("written figures/divergence_decomposition.{pdf,png}\n")


## ---------------------------------------------------------------------------
## Figure: RPS, paired against PO, as a percentage of PO's RPS
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. Every model is fitted to the same dataset within a
# replicate, so the RPS difference from PO is formed per replicate and then
# averaged (summaries/paired_results.rds, metric == "rps"). That removes the
# replicate-level variation common to all models, and the Monte Carlo error of
# the difference is 4-10 times smaller than that of either mean alone -- small
# enough to separate the models at 200 replicates, which the absolute means
# are not.
#
# THE SCALE. The difference is divided by PO's mean RPS in the same (DGM, n)
# cell and shown as a percentage: "+18%" means the model's expected RPS is
# 18% worse than PO's, "-23%" that it is 23% better. This is scale-free, so
# one y axis serves every panel; and because both numerator and denominator
# are O(1/n) for the estimation part, it is roughly flat in n the way the
# n-scaled divergence figure is, without the factor n in the label. The ratio
# and its Monte Carlo error (`rel_diff`, `rel_diff_mcse`, a delta-method MCSE
# that carries the within-replicate covariance of the two scores) are computed
# by process_main_results.R from the per-replicate values; the interval is
# +/- 1.96 of that MCSE.
#
# Negative favors the model over PO; PO is the zero line and is not drawn.

paired <- readRDS("summaries/paired_results.rds")
if (!"rel_diff" %in% names(paired)) {
  stop("paired_results.rds has no rel_diff column; re-run process_main_results.R.")
}

rps_dat <-
  paired %>%
  filter(metric == "rps") %>%
  relabel() %>%
  transmute(
    scenario, n, n_f, method,
    pct       = 100 * rel_diff,
    pct_lower = 100 * rel_lower,
    pct_upper = 100 * rel_upper
  )

p_rps <-
  ggplot(rps_dat, aes(x = n_f, y = pct, color = method, group = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50") +
  geom_errorbar(aes(ymin = pct_lower, ymax = pct_upper),
                position = position_dodge(width = dodge_w), width = 0.3, linewidth = 0.4) +
  geom_point(position = position_dodge(width = dodge_w), size = 2) +
  facet_wrap(~ scenario, ncol = 3) +
  scale_color_manual(values = method_colors, name = "Model", drop = TRUE) +
  scale_y_continuous(labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%")) +
  labs(
    x = "Sample size n",
    y = "Expected RPS relative to PO  (negative favors the model)"
  ) +
  guides(color = guide_legend(nrow = 1)) +
  theme_sims()

save_figure(p_rps, "rps_paired")

cat("written figures/rps_paired.{pdf,png}\n")


## ---------------------------------------------------------------------------
## Figure: rejection rate of the primary test of the treatment effect
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. P(reject H0: no treatment effect) at alpha = 0.05 for each
# model's PRIMARY test -- the likelihood ratio test for PO, MR and the TsCO
# models (1 df for PO; K - 1 = 5 for MR; 2 for PO|C|PO; 1 + (K - C) = 3 for
# PO|4|MR) and the efficient score test for CPPO (2 df). The rate is
# UNCONDITIONAL: a replicate whose test could not be computed counts as a
# non-rejection, so the plotted quantity is the operating characteristic of
# the procedure as it would be used, not of the subset where it worked
# (summary_results.rds, `p_reject`; `p_no_test` is the complement's share,
# at most 2.5% here and only for CPPO at n = 200). CPPO's LRT, its
# sensitivity analysis, is in the `*_alt` columns and is not drawn.
#
# DGM1 is the null, so its panel shows size; the dashed line is 0.05 and the
# shaded band is +/- 1.96 binomial MCSE around it at the number of replicates
# run, i.e. where a correctly calibrated test should land. In the other panels
# the same line is the floor. Error bars are +/- 1.96 binomial MCSE of the
# observed rate.

summ <- readRDS("summaries/summary_results.rds")

alpha <- 0.05

rej_dat <-
  summ %>%
  relabel() %>%
  transmute(
    scenario, n, n_f, method,
    p_reject,
    mcse  = sqrt(p_reject * (1 - p_reject) / n_rep),
    lower = pmax(0, p_reject - 1.96 * mcse),
    upper = pmin(1, p_reject + 1.96 * mcse),
    n_rep
  )

# The calibration band for the null panel only: alpha +/- 1.96 sqrt(alpha(1-alpha)/n_rep).
null_band <-
  rej_dat %>%
  filter(scenario == scenario_labels["null"]) %>%
  distinct(scenario, n_rep) %>%
  mutate(lower = alpha - 1.96 * sqrt(alpha * (1 - alpha) / n_rep),
         upper = alpha + 1.96 * sqrt(alpha * (1 - alpha) / n_rep))

p_rej <-
  ggplot(rej_dat, aes(x = n_f, y = p_reject, fill = method, group = method)) +
  geom_rect(data = null_band, inherit.aes = FALSE,
            aes(xmin = -Inf, xmax = Inf, ymin = lower, ymax = upper),
            fill = "grey85", alpha = 0.6) +
  geom_col(position = position_dodge(width = dodge_w), width = dodge_w) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                position = position_dodge(width = dodge_w), width = 0.25,
                linewidth = 0.3, color = "grey20") +
  geom_hline(yintercept = alpha, linetype = "dashed", linewidth = 0.3, color = "grey30") +
  facet_wrap(~ scenario, ncol = 3) +
  scale_fill_manual(values = method_colors, name = "Model") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     labels = label_percent(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = "Sample size n",
    y = "Rejection rate of the primary test (alpha = 0.05)"
  ) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_sims()

save_figure(p_rej, "rejection_rate")

cat("written figures/rejection_rate.{pdf,png}\n")


## ---------------------------------------------------------------------------
## Figure: bias of the estimated risk difference for the top category
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. Delta_5 = r_5(1) - r_5(0), the treatment effect on the
# marginal probability of the top category (death in the ECMO example),
# averaged over W. Each point is the mean over replicates of
# (estimate - truth), with +/- 1.96 MCSE; the zero line is unbiasedness. The
# probability scale is the one scale on which every model class estimates
# the same quantity. Bias that does not shrink with n is approximation error
# on this estimand: a class that cannot represent a treatment that moves the
# non-fatal categories without moving death (PO, under DGM4) has to put part
# of that shift on death. RMSE is in summaries/risk_difference_results.rds
# for the variance side of the trade-off. Requires a run whose score files
# carry the marginal risks; skipped otherwise.

rd_path <- "summaries/risk_difference_results.rds"
if (file.exists(rd_path)) {
  rd <- readRDS(rd_path)
  top <- as.character(max(as.integer(rd$category)))

  rd_dat <-
    rd %>%
    filter(category == top) %>%
    relabel() %>%
    transmute(
      scenario, n, n_f, method,
      bias_pp  = 100 * bias,
      lower_pp = 100 * (bias - 1.96 * bias_mcse),
      upper_pp = 100 * (bias + 1.96 * bias_mcse),
      truth_pp = 100 * rd_true
    )

  # The true effect, printed once per panel so that the bias can be read
  # against the size of what is being estimated.
  rd_truth <- rd_dat %>% distinct(scenario, truth_pp) %>%
    mutate(label = sprintf("true \u0394 = %+.1f pp", truth_pp))

  p_rd <-
    ggplot(rd_dat, aes(x = n_f, y = bias_pp, color = method, group = method)) +
    geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50") +
    geom_errorbar(aes(ymin = lower_pp, ymax = upper_pp),
                  position = position_dodge(width = dodge_w), width = 0.3, linewidth = 0.4) +
    geom_point(position = position_dodge(width = dodge_w), size = 2) +
    geom_text(data = rd_truth, inherit.aes = FALSE,
              aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1.5,
              size = 2.6, color = "grey30") +
    facet_wrap(~ scenario, ncol = 3) +
    scale_color_manual(values = method_colors, name = "Model") +
    labs(
      x = "Sample size n",
      y = expression("Bias of " * hat(Delta)[5] * ", percentage points")
    ) +
    guides(color = guide_legend(nrow = 1)) +
    theme_sims()

  save_figure(p_rd, "risk_difference")
  cat("written figures/risk_difference.{pdf,png}\n")
} else {
  cat("no ", rd_path, ": the run predates marginal risks; risk_difference figure skipped\n", sep = "")
}
