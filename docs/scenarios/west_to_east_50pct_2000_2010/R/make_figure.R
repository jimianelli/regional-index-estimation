# Run from this scenario directory after generating the saved fit/interval tables.
# This script reads the existing results; it never regenerates surveys or fits.
source("config.R")
library(ggplot2)
library(patchwork)

observations <- read.csv("data/area_observations.csv")
totals <- read.csv("output/total_estimates.csv")
intervals <- read.csv("output/replicate_01_intervals90.csv")
diagnostics <- read.csv("output/fit_diagnostics.csv")
obs <- subset(observations, replicate == config$plot_replicate)
est <- subset(totals, replicate == config$plot_replicate)
diags <- subset(diagnostics, replicate == config$plot_replicate)
stopifnot(nrow(obs) == 141L, nrow(est) == 94L, nrow(diags) == 4L)
obs$area <- factor(obs$area, levels = config$areas,
                   labels = c("Western", "Central", "Eastern"))
est <- merge(est, intervals[, c("replicate", "year", "method", "lower90", "upper90")],
             by = c("replicate", "year", "method"), sort = FALSE)
stopifnot(nrow(est) == 94L, all(is.finite(est$lower90)),
          all(is.finite(est$upper90)), all(est$lower90 <= est$upper90))
est <- est[order(est$method, est$year), ]
obs <- obs[order(obs$area, obs$year), ]
truth <- unique(est$truth)
stopifnot(length(truth) == 1L)
window_layer <- function() annotate(
  "rect", xmin = config$movement_start, xmax = config$movement_end,
  ymin = -Inf, ymax = Inf, fill = "#737b82", alpha = .10)

base_theme <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(color = "#45515d", size = 11),
        strip.text = element_text(face = "bold", size = 12),
        legend.position = "top", legend.title = element_blank(),
        plot.margin = margin(8, 16, 8, 8))
area_colors <- c(Western = "#0072B2", Central = "#009E73", Eastern = "#CC79A7")
p_area <- ggplot(obs, aes(year, observation, color = area)) +
  window_layer() +
  geom_line(linewidth = .35, alpha = .6) + geom_point(size = 1.6) +
  geom_line(aes(y = true_biomass), color = "#161d25", linetype = "dashed", linewidth = .9) +
  facet_wrap(~ area, nrow = 1) + scale_color_manual(values = area_colors) +
  scale_x_continuous(breaks = c(1980, 2000, 2010, 2026)) +
  scale_y_continuous(limits = c(0, max(obs$observation, obs$true_biomass) * 1.10),
                     expand = expansion(mult = c(0, 0))) +
  labs(title = "Survey observations and changing area biomass",
       subtitle = sprintf("Black dashed: true area biomass  |  Observation CV = 30%%  |  Gray window: %s\u2013%s redistribution",
                          config$movement_start, config$movement_end),
       x = NULL, y = "Relative biomass") +
  base_theme + theme(legend.position = "none")

cols <- c("A: fit areas, then sum" = "#D55E00", "B: sum surveys, then fit" = "#0072B2")
yr <- range(c(est$lower90, est$upper90, truth))
yr <- yr + c(-1, 1) * max(diff(yr) * .05, .02)
p_total <- ggplot(est, aes(year, estimate, color = method, fill = method)) +
  window_layer() +
  geom_ribbon(aes(ymin = lower90, ymax = upper90), alpha = .15, color = NA) +
  geom_line(aes(y = lower90), linewidth = .5, linetype = "dotted") +
  geom_line(aes(y = upper90), linewidth = .5, linetype = "dotted") +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = truth, color = "#161d25", linetype = "dashed", linewidth = .75) +
  scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = c(1980, 1990, 2000, 2010, 2020, 2026)) +
  coord_cartesian(ylim = yr) +
  labs(title = "Two REMA applications to the same surveys",
       subtitle = sprintf("90%% pointwise bands conditional on fitted process variance  |  Black dashed: true total = %g", truth),
       x = "Year", y = "Total relative biomass") + base_theme

diagnostic_note <- sprintf(
  "Four native REMA fits: %d near-zero process variances; %d optimizer flags; %d non-positive-definite Hessians. Maximum |gradient|: %.2g.",
  sum(diags$near_boundary, na.rm = TRUE), sum(diags$convergence != 0, na.rm = TRUE),
  sum(!diags$sdreport_pdHess, na.rm = TRUE), max(diags$max_abs_gradient, na.rm = TRUE))
fig <- (p_area / p_total) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(title = config$title,
    subtitle = sprintf("Alaska pollock \u00b7 West-to-east redistribution \u00b7 One realization \u00b7 Constant total biomass %g", truth),
    caption = paste(diagnostic_note,
      "Bands use exact Gaussian state uncertainty at each saved process SD; A propagates uncertainty through the nonlinear sum of independent area estimates.",
      "Process-variance estimation uncertainty is omitted. Native log centering differs from arithmetic truth; this single realization does not establish repeated-simulation coverage.",
      sep = "\n"),
    theme = theme(plot.title = element_text(size = 20, face = "bold", color = "#182b3a"),
                  plot.subtitle = element_text(size = 13, color = "#45515d"),
                  plot.caption = element_text(size = 9, hjust = 0, color = "#45515d"),
                  plot.background = element_rect(fill = "white", color = NA)))
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("output/figures/redistribution_01_comparison.png", fig,
       width = 12.5, height = 8.8, dpi = 180, bg = "white")
ggsave("output/figures/redistribution_01_comparison.pdf", fig,
       width = 12.5, height = 8.8, bg = "white")
