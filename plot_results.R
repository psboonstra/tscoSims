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
#   divergence_decomposition   2n * T_n(M) = 2n * E_n(M) + 2n * A(M), stacked per
#                              model and sample size (estimation part at the
#                              bottom), one panel per DGM
#   rps_paired                 expected RPS relative to PO, paired within replicate
#   rejection_rate             P(reject) of each model's primary test
#   risk_difference            bias of the estimated treatment effect on the
#                              probability of the top category (needs a run
#                              that stored marginal risks)
#   dgm_true_probs             (supplement) the true category probabilities of
#                              each DGM at a few covariate patterns; needs no
#                              simulation output, only sim_functions/true_probs.R

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
})



## ---------------------------------------------------------------------------
## Shared labels, order, palette, theme
## ---------------------------------------------------------------------------

# Scenarios in the manuscript's DGM order, with its labels. The code names are
# what the summary tables carry.
# Figure order is this table's order (not the run order in run_sims.R): the
# first row holds the non-TsCO truths, the second the TsCO family.
scenario_labels <- c(
  null            = "DGM1: PO (null)",
  po_alt          = "DGM2: PO",
  cppo_alt        = "DGM3: CPPO",
  none_true       = "DGM4: none",
  tsco_alt        = "DGM5: TsCO",
  tsco_alt_stage1 = "DGM6: TsCO, lower only",
  tsco_alt_stage2 = "DGM7: TsCO, upper only",
  tsco_alt_wsign  = "DGM8: TsCO, covariate reverses sign"
)
scenario_levels <- names(scenario_labels)

# BASELINE. The summaries hold the main-text scenarios (ECMO control-arm
# baseline, bare DGM names) and the supplement's sensitivity scenarios (the
# same DGMs under other baselines, named "<dgm>_<baseline>"; see BASELINES in
# sim_functions/true_probs.R). One run of this script draws one baseline, so
# every figure keeps its eight panels; the labels are the DGM labels above and
# the files carry the baseline as a suffix ("divergence_decomposition_uniform").
# Default is the main text:   plot_baseline <- "uniform"; source("plot_results.R")
source("sim_functions/true_probs.R")
if (!exists("plot_baseline")) plot_baseline <- "ecmo"
stopifnot(plot_baseline %in% names(BASELINES))
fig_suffix <- if (identical(plot_baseline, "ecmo")) "" else paste0("_", plot_baseline)
cat("plot_results: baseline ", plot_baseline, "\n", sep = "")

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

# Hue for the model FAMILY, lightness within it. PO, CPPO and MR each get an
# Okabe-Ito hue; the three TsCO models share one hue (purple, which none of
# the others use and which stays separable from blue and green under the
# common color-vision deficiencies) in three lightness steps: the primary
# TsCO model, PO|5|PO, is darkest, and the two C = 4 variants lighter. So the
# TsCO trio reads as one block in every panel, and the dodge order keeps them
# adjacent. Used identically in every figure.
method_colors <- c(
  "PO"      = "#0072B2",
  "CPPO"    = "#D55E00",
  "PO|5|PO" = "#54288F",
  "PO|4|PO" = "#8B5FBF",
  "PO|4|MR" = "#B79BD6",
  "MR"      = "#009E73"
)

relabel <- function(d) {
  parts <- scenario_parts(d$scenario)
  d %>%
    mutate(dgm = parts$dgm, baseline = parts$baseline) %>%
    filter(baseline == plot_baseline) %>%
    mutate(
      scenario = factor(scenario_labels[dgm], levels = scenario_labels),
      method   = factor(method_labels[method], levels = method_labels),
      n_f      = factor(n, levels = sort(unique(n)))
    )
}

# OUTPUT TARGET. "paper" (default) renders for the printed page; "slides"
# renders for a 16:9 screen and writes to figures/slides/. Set it before
# sourcing:   output_target <- "slides"; source("plot_results.R")
if (!exists("output_target")) output_target <- "paper"
stopifnot(output_target %in% c("paper", "slides"))
for_slides <- identical(output_target, "slides")

# PRINTED SIZE. Figures are rendered at the width they will occupy on the page,
# so the font sizes set here are the font sizes the reader sees. (A 10-inch
# figure placed with \includegraphics[width=\textwidth] in a 6.5-inch text
# block shrinks every label by a third, and the 6-pt labels become 4 pt.) Set
# fig_width to the manuscript's \textwidth in inches (\the\textwidth gives
# it in pt; divide by 72.27).
#
# Eight DGM panels: on the page, 4 rows x 2 columns filled down the columns,
# so that the non-TsCO truths (DGM1-4) form the left column and the TsCO
# truths (DGM5-8) the right; on a slide, 2 rows x 4 columns with the same
# grouping by row, at the 16:9 shape of the screen and with larger type.
if (for_slides) {
  fig_dir     <- file.path("figures", "slides")
  fig_width   <- 11
  fig_height  <- 5.6
  facet_dgm   <- function() facet_wrap(~ scenario, ncol = 4)
  base_size   <- 12
  label_size  <- 3.1   # geom_text labels (% infinite, true Delta): ~9 pt
  point_size  <- 2.8
} else {
  fig_dir     <- "figures"
  fig_width   <- 6.5   # 469.75502 / 72.27 = textwidth / points per inch
  fig_height  <- 7.2
  facet_dgm   <- function() facet_wrap(~ scenario, ncol = 2, dir = "v")
  base_size   <- 9
  label_size  <- 2.7   # ~7.7 pt
  point_size  <- 2
}
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

theme_sims <- function(base_size = get("base_size", envir = globalenv())) {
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

# Graphics devices chosen by what this R can do. Every label with a symbol
# (multiplication sign, Delta, subscripts) is plotmath, which any device
# renders; cairo is used where it actually loads (Linux, or macOS with
# XQuartz) and the platform default otherwise (Quartz on macOS), so the
# script runs the same everywhere. The test opens a cairo device once rather
# than asking capabilities("cairo"), because a CRAN macOS build reports TRUE
# there and still fails at run time with "failed to load cairo DLL".
cairo_loads <- function() {
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f), add = TRUE)
  ok <- tryCatch(
    withCallingHandlers({ cairo_pdf(f); dev.off(); TRUE },
                        warning = function(w) stop(conditionMessage(w))),
    error = function(e) FALSE)
  isTRUE(ok)
}
has_cairo <- cairo_loads()
pdf_device <- if (has_cairo) cairo_pdf else pdf
png_type <- if (has_cairo) "cairo" else if (isTRUE(capabilities("aqua"))) "quartz" else getOption("bitmapType", "Xlib")

save_figure <- function(p, name, width = fig_width, height = fig_height) {
  name <- paste0(name, fig_suffix)
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height,
         device = pdf_device)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 200,
         device = png, type = png_type)
  cat("written ", file.path(fig_dir, name), ".{pdf,png}\n", sep = "")
  invisible(p)
}


## ---------------------------------------------------------------------------
## Figure (supplement): true category probabilities of each DGM
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. One panel per DGM in the same 2 x 4 layout as the results
# figures. Within a panel, one stacked bar per covariate pattern (Z, W), the
# stack being the six true category probabilities Pr(Y = k | Z, W), level 0 at
# the bottom and the top level (5, the stage-2 category) at the top in black.
# Bars are paired by W with Z = 0 on the left and Z = 1 on the right of each
# pair, so the treatment effect at a given W is the change between neighbors
# and the covariate effect is the change across pairs.
#
# COVARIATE PATTERNS. W is N(0, 1) in every DGM, so W in {-1, 0, +1} are the
# center and one standard deviation either side. W = 0 is where every DGM
# shares the common baseline at Z = 0 (for ECMO, the manuscript's Table 5 column), so
# that bar is identical in all eight panels by construction; the Z = 1 bar at
# W = 0 reproduces the manuscript's treatment-arm vectors. W = +/- 1 is what
# separates DGM8 from DGM5: their treatment effects are identical, and only
# the W pattern differs (W pushes the lower categories and the top category
# in opposite directions under DGM8). Change `w_grid` to show other values.
#
# The plotted numbers are also written to figures/dgm_true_probs.csv so the
# supplement can carry them as a table.

w_grid <- c(-1, 0, 1)

cov_grid <- expand.grid(A = c(0, 1), W = w_grid)

# The eight DGMs under the plotted baseline; `dgm` is the bare DGM name the
# labels are keyed by, `scenario` the full name.
dgm_probs <-
  bind_rows(lapply(names(scenario_labels), function(d) {
    s <- scenario_names(plot_baseline, d)
    p <- true_prob_scenario(cov_grid, s, cutoff_level = "5")
    as_tibble(p) %>%
      mutate(scenario = s, dgm = d, Z = cov_grid$A, W = cov_grid$W, .before = 1)
  }))

write.csv(dgm_probs %>% mutate(scenario = scenario_labels[dgm], across(all_of(BASELINE_LEVELS), ~ round(.x, 4))) %>% select(-dgm),
          file.path(fig_dir, paste0("dgm_true_probs", fig_suffix, ".csv")), row.names = FALSE)

# Bars at numeric x so that pairs (Z = 0, Z = 1) sit closer together than the
# W groups do: within-pair spacing 1, between-pair spacing 1.4.
pair_gap <- 2.4

dgm_long <-
  dgm_probs %>%
  pivot_longer(all_of(BASELINE_LEVELS), names_to = "level", values_to = "prob") %>%
  mutate(
    scenario = factor(scenario_labels[dgm], levels = scenario_labels),
    level    = factor(level, levels = BASELINE_LEVELS),
    x        = (match(W, w_grid) - 1) * pair_gap + Z,
    x_label  = sprintf("Z=%d\nW=%g", Z, W)
  )

x_breaks <- dgm_long %>% distinct(x, x_label) %>% arrange(x)

# Levels 0-4 on a truncated viridis ramp (yellow to steel blue) and level 5
# black. Multi-hue rather than grey because adjacent-segment contrast is what
# makes the 3-6% categories readable, and the ramp stops at a MID tone so that
# level 4 stands out against the black top category: the CPPO departure
# (DGM3) is category 4 nearly vanishing under treatment, and a full-range
# viridis puts level 4 in a dark purple that merges with level 5.
level_fills <- c(viridis_pal(option = "D", begin = 0.95, end = 0.35)(5), "black")
names(level_fills) <- BASELINE_LEVELS

p_dgm <-
  ggplot(dgm_long, aes(x = x, y = prob, fill = level)) +
  # reverse = TRUE stacks the first level at the bottom
  geom_col(position = position_stack(reverse = TRUE), width = 0.8,
           color = "white", linewidth = 0.25) +
  facet_dgm() +
  scale_fill_manual(values = level_fills, name = "Outcome level",
                    guide = guide_legend(nrow = 1)) +
  scale_x_continuous(breaks = x_breaks$x, labels = x_breaks$x_label) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Covariate pattern", y = "True probability, Pr(Y = k | Z, W)") +
  theme_sims() +
  theme(panel.grid.major.y = element_blank())

save_figure(p_dgm, "dgm_true_probs")



## ---------------------------------------------------------------------------
## Figure (supplement): true treatment effect of each DGM, per category
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. The companion of dgm_true_probs: for each DGM, the true
# treatment effect on each category probability,
#   100 * [ Pr(Y = k | Z = 1, W) - Pr(Y = k | Z = 0, W) ]   in percentage points,
# one group of bars per category k, one bar per W in `w_grid`. This is the
# quantity the stacked bars make hard to read: a 3.5 point effect on the top
# category is a sliver of a 47% block there but a bar of its own here. The
# bar at k = 5 is the estimand Delta_5(W) of the risk_difference figure before
# averaging over W; the W-to-W variation within a group is the
# non-collapsibility of a logit-scale effect on the probability scale.
#
# What to look for: DGM1 is empty (null); DGM2 and DGM3 differ only at
# k = 4 and 5, where CPPO's b2 = -0.1 gives the top category a log-odds effect
# of -0.4 instead of -0.5 and category 4 absorbs the difference (the
# departure is bounded by the 3% baseline mass of category 4); DGM5 vs DGM6 vs
# DGM7 differ in whether the top-category bar is present, zero, or the only
# nonzero one; DGM8 has DGM5's bars at W = 0 and differs from it only in how
# the bars move with W.

dgm_diff <-
  dgm_long %>%
  select(scenario, Z, W, level, prob) %>%
  pivot_wider(names_from = Z, values_from = prob, names_prefix = "Z") %>%
  mutate(diff_pp = 100 * (Z1 - Z0),
         W_f = factor(W, levels = w_grid, labels = paste0("W = ", w_grid)))

w_fills <- setNames(c(grey(0.78), grey(0.50), "black"), levels(dgm_diff$W_f))

p_dgm_diff <-
  ggplot(dgm_diff, aes(x = level, y = diff_pp, fill = W_f)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
  geom_col(position = position_dodge(width = 0.8), width = 0.8) +
  facet_dgm() +
  scale_fill_manual(values = w_fills, name = "Covariate",
                    guide = guide_legend(nrow = 1)) +
  labs(x = "Outcome level k",
       y = expression("True treatment effect,  " * 100 %*% "[" * Pr(Y == k ~ "|" ~ Z == 1, W) - Pr(Y == k ~ "|" ~ Z == 0, W) * "]")) +
  theme_sims()

save_figure(p_dgm_diff, "dgm_true_effects")


## ---------------------------------------------------------------------------
## Results figures need processed summaries for the plotted baseline
## ---------------------------------------------------------------------------
decomp_all <- readRDS("summaries/decomposition_results.rds")
if (!any(scenario_parts(decomp_all$scenario)$baseline == plot_baseline)) {
  cat("plot_results: no processed results for baseline '", plot_baseline,
      "' in summaries/ (run its arrays and process_main_results.R); only the DGM figures were drawn\n", sep = "")
  quit(save = "no", status = 0)
}


## ---------------------------------------------------------------------------
## Figure: divergence decomposition, n * T_n = n * A + n * E_n
## ---------------------------------------------------------------------------
#
# WHAT IS PLOTTED. For each (DGM, n, model) one bar of height 2n * T_n(M),
# split into the estimation part 2n * E_n(M) (light) at the BOTTOM and the
# approximation part 2n * A(M) (solid, exact, no Monte Carlo error) on top.
# The estimation part sits on the axis so that its near-constancy across n
# and across DGMs can be read directly against the gridlines; the
# approximation part is what varies, and it is the top of the bar.
#
# NO ERROR BARS. The only Monte Carlo error in the bar is in the estimation
# part, and with 5000 replicates 2n * MCSE is at most about 0.2 on an axis
# that runs to 30 -- a 95% interval narrower than the bar outline. The
# script prints the largest value so the caption can state it in one
# sentence instead; the other figures keep their error bars because there
# the MC error is a visible fraction of the effect.
#
# WHY TIMES 2n. A(M) is fixed while E_n(M) is O(1/n): on the raw scale the
# bars at n = 1000 are a tenth the height of those at n = 200 and the model
# differences are invisible. Scaling by n makes the estimation part flat in n;
# the factor 2 puts it at the parameter count d_M where the class contains
# the truth, since the limit law of n * E_n has mean (1/2) tr(J H^-1) = d_M / 2
# there (and some other constant under misspecification). So the light
# segments read as parameter counts -- PO 7, CPPO 8, PO|5|PO 9, PO|4|PO 9,
# PO|4|MR 11, MR 15 -- and the approximation part grows linearly, so a panel
# shows the approximation error overtaking the estimation error as n grows,
# which is what the decomposition is for. "Flat" is approximate: the
# finite-only mean of 2n * E_n drifts down toward d_M by a few tenths from
# n = 200 to 1000 (e.g. PO 7.5 -> 7.0, MR 16.2 -> 15.3), and under DGM3 at
# n = 200 it is pulled below d_M for the classes with a large infinite
# fraction, because conditioning on a finite value censors the worst draws.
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
    method_est = factor(paste0(method, " (est)"), levels = paste0(method_labels, " (est)")),
    nA     = 2 * n * approx_div,
    nE     = 2 * n * mean_est_div_finite,
    total  = nA + nE,
    mcse   = 2 * n * est_div_mcse,
    frac_inf = frac_div_infinite,
    inf_label = ifelse(frac_inf >= 0.01, sprintf("%.0f%%", 100 * frac_inf), "")
  )

# For the caption: the largest Monte Carlo standard error on the plotted
# scale, in place of error bars (see the header comment).
cat(sprintf("divergence figure: max 2n * MCSE of the estimation part = %.2f (%s, n = %d, %s); max 1.96 * MCSE = %.2f\n",
            max(div_dat$mcse),
            as.character(div_dat$scenario[which.max(div_dat$mcse)]),
            div_dat$n[which.max(div_dat$mcse)],
            as.character(div_dat$method[which.max(div_dat$mcse)]),
            1.96 * max(div_dat$mcse)))

# n * A below ~0.01 is a correctly specified class (A is 1e-17 numerically);
# such a slice would be invisible anyway, so nothing needs clamping.

# The light segment is an opaque tint (the method color mixed 40:60 with the
# white panel background, which is what alpha = 0.4 over theme_bw() renders
# as). It has to be opaque because it is drawn OVER the solid full-height bar:
# ggplot2 cannot stack and dodge in one layer, so the "stack" is a solid bar
# of height 2n * T_n with the tinted estimation bar laid over its bottom. A
# translucent overlay would blend with the solid color underneath instead of
# reading as the light component.
tint <- function(cols, keep = 0.4) {
  m <- grDevices::col2rgb(cols)
  grDevices::rgb(t(keep * m + (1 - keep) * 255), maxColorValue = 255)
}
method_colors_est <- setNames(tint(method_colors), paste0(names(method_colors), " (est)"))

p_div <-
  ggplot(div_dat, aes(x = n_f, group = method)) +
  # Full bar, solid: its visible remainder above the tinted overlay is the
  # approximation part.
  geom_col(aes(y = total, fill = method, alpha = "approx"),
           position = position_dodge(width = dodge_w), width = dodge_w) +
  # Estimation part, tinted, on the axis.
  geom_col(aes(y = nE, fill = method_est, alpha = "est"),
           position = position_dodge(width = dodge_w), width = dodge_w) +
  geom_text(aes(y = total, label = inf_label),
            position = position_dodge(width = dodge_w),
            angle = 90, hjust = -0.15, size = label_size, color = "grey20") +
  facet_dgm() +
  scale_fill_manual(values = c(method_colors, method_colors_est),
                    breaks = names(method_colors), name = "Model") +
  # alpha carries the component legend only; both components render opaque
  # (the tint is baked into the fill), so the legend swatches get their
  # transparency from override.aes.
  scale_alpha_manual(values = c(approx = 1, est = 1), breaks = c("approx", "est"),
                     labels = c(expression("Approximation, " * 2 * n %*% A(M)),
                                expression("Estimation, " * 2 * n %*% E[n](M))),
                     name = "Component") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    x = "Sample size n",
    y = if (for_slides) expression(2 * n %*% T[n](M) == 2 * n %*% E[n](M) + 2 * n %*% A(M)) else
      expression(2 * n %*% "divergence,  " * 2 * n %*% T[n](M) == 2 * n %*% E[n](M) + 2 * n %*% A(M))
  ) +
  guides(fill  = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = 1)),
         alpha = guide_legend(order = 2, nrow = 1,
                              override.aes = list(fill = "grey40", alpha = c(1, 0.4)))) +
  theme_sims()

save_figure(p_div, "divergence_decomposition")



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
  geom_point(position = position_dodge(width = dodge_w), size = point_size) +
  facet_dgm() +
  scale_color_manual(values = method_colors, name = "Model", drop = TRUE) +
  scale_y_continuous(labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%")) +
  labs(
    x = "Sample size n",
    y = "Expected RPS relative to PO  (negative favors the model)"
  ) +
  guides(color = guide_legend(nrow = 1)) +
  theme_sims()

save_figure(p_rps, "rps_paired")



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
  facet_dgm() +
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
    mutate(label = sprintf("'true '*Delta == '%+.1f pp'", truth_pp))

  p_rd <-
    ggplot(rd_dat, aes(x = n_f, y = bias_pp, color = method, group = method)) +
    geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50") +
    geom_errorbar(aes(ymin = lower_pp, ymax = upper_pp),
                  position = position_dodge(width = dodge_w), width = 0.3, linewidth = 0.4) +
    geom_point(position = position_dodge(width = dodge_w), size = point_size) +
    geom_text(data = rd_truth, inherit.aes = FALSE,
              aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1.5,
              size = label_size, color = "grey30", parse = TRUE) +
    facet_dgm() +
    scale_color_manual(values = method_colors, name = "Model") +
    labs(
      x = "Sample size n",
      y = expression("Bias of " * hat(Delta)[5] * ", percentage points")
    ) +
    guides(color = guide_legend(nrow = 1)) +
    theme_sims()

  save_figure(p_rd, "risk_difference")
} else {
  cat("no ", rd_path, ": the run predates marginal risks; risk_difference figure skipped\n", sep = "")
}
