source("config.R")
library(ggplot2)
library(patchwork)
observations <- read.csv("data/area_observations.csv")
totals <- read.csv("output/total_estimates.csv")
obs <- subset(observations, replicate == config$plot_replicate)
obs$area <- factor(obs$area, levels = config$areas,
                   labels = c("Western", "Central", "Eastern"))
est <- subset(totals, replicate == config$plot_replicate)
intervals <- read.csv("output/replicate_01_intervals90.csv")
est <- merge(est, intervals[, c("replicate", "year", "method", "lower90", "upper90")],
             by = c("replicate", "year", "method"), sort = FALSE)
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
  geom_hline(yintercept = config$biomass_per_area, color = "#161d25", linetype = "dashed", linewidth = .6) +
  geom_line(linewidth = .35, alpha = .6) + geom_point(size = 1.6) +
  facet_wrap(~ area, nrow = 1) + scale_color_manual(values = area_colors) +
  scale_x_continuous(breaks = c(1980, 2000, 2026)) +
  scale_y_continuous(limits = c(0, max(obs$observation) * 1.10), expand = expansion(mult = c(0, 0))) +
  labs(title = "Survey observations in each area", subtitle = "Dashed line: true biomass = 1 per area  |  Independent observation CV = 30%",
       x = NULL, y = "Relative biomass") + base_theme + theme(legend.position = "none")
cols <- c("A: fit areas, then sum" = "#D55E00", "B: sum surveys, then fit" = "#0072B2")
truth <- 3 * config$biomass_per_area
yr <- range(c(est$lower90, est$upper90, truth)) + c(-.025, .025) * config$biomass_per_area
p_total <- ggplot(est, aes(year, estimate, color = method, fill = method)) +
  geom_ribbon(aes(ymin = lower90, ymax = upper90), alpha = .15, color = NA) +
  geom_line(aes(y = lower90), linewidth = .5, linetype = "dotted") +
  geom_line(aes(y = upper90), linewidth = .5, linetype = "dotted") +
  geom_hline(yintercept = truth, color = "#161d25", linetype = "dashed", linewidth = .7) +
  geom_line(linewidth = 1.1) + scale_color_manual(values = cols) +
  scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = c(1980, 1990, 2000, 2010, 2020, 2026)) +
  coord_cartesian(ylim = yr) +
  annotate("text", x = 1980.5, y = truth - .004 * config$biomass_per_area,
           label = "True total = 3", hjust = 0, vjust = 1, size = 3.5) +
  labs(title = "Two REMA applications to the same surveys",
       subtitle = "90% pointwise bands, conditional on fitted process variance  |  Native point estimates unchanged",
       x = "Year", y = "Total relative biomass") + base_theme
fig <- (p_area / p_total) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(title = config$title,
    subtitle = "Alaska pollock · Constant equal biomass · Replicate 1 of 5 (selected in advance)",
    caption = paste("All four fits shown are near the zero-process-variance boundary; central and combined fits have optimizer flags.",
                    "Bands use exact conditional Gaussian states; regional uncertainty is propagated through their sum. Process-variance estimation uncertainty is omitted.",
                    "Native log centering differs from arithmetic truth. Both bands enclose 3 in all 47 displayed years; this is one-run containment, not empirical coverage.",
                    sep = "\n"),
    theme = theme(plot.title = element_text(size = 20, face = "bold", color = "#182b3a"),
                  plot.subtitle = element_text(size = 13, color = "#45515d"),
                  plot.caption = element_text(size = 9, hjust = 0, color = "#45515d"),
                  plot.background = element_rect(fill = "white", color = NA)))
ggsave("output/figures/replicate_01_comparison.png", fig, width = 12.5, height = 8.5, dpi = 180, bg = "white")
ggsave("output/figures/replicate_01_comparison.pdf", fig, width = 12.5, height = 8.5, bg = "white")
