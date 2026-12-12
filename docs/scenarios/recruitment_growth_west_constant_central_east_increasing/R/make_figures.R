# Run from the scenario directory after R/summarize_results.R.
# Figures use saved point estimates and conditional intervals; no models are fitted.
library(ggplot2)
library(patchwork)
source("config.R")
destination <- "output/figures"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
regional <- read.csv("output/regional_plot_data.csv")
total <- read.csv("output/total_plot_data.csv")
changes <- read.csv("output/endpoint_changes.csv")
performance <- read.csv("output/total_performance.csv")
observations <- read.csv("data/area_observations.csv")
truth <- read.csv("data/truth.csv")
if ("replicate" %in% names(observations)) {
  observations <- subset(observations, replicate == config$plot_replicate)
}
if ("replicate" %in% names(truth)) {
  truth <- subset(truth, replicate == config$plot_replicate)
}
truth_total <- aggregate(biomass ~ year, truth, sum)

colors <- c(A = "#B44B00", B = "#0072B2", C = "#6A1B9A")
line_types <- c(A = "longdash", B = "dotdash", C = "solid")
point_shapes <- c(A = 17, B = 15, C = 16)
labels <- c(A = "A: fit areas, then sum", B = "B: sum surveys, then fit", C = "C: joint covariance REMA")
common_scales <- function() list(
  scale_color_manual(values = colors, breaks = names(labels), limits = names(labels), labels = labels),
  scale_fill_manual(values = colors, breaks = names(labels), limits = names(labels), labels = labels, guide = "none"),
  scale_linetype_manual(values = line_types, breaks = names(labels), limits = names(labels), labels = labels),
  scale_shape_manual(values = point_shapes, breaks = names(labels), limits = names(labels), labels = labels))
base_theme <- theme_minimal(base_size = 12.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    strip.text = element_text(face = "bold", size = 12, lineheight = 1.1),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "#45515d", size = 11, lineheight = 1.15),
    legend.position = "top", legend.title = element_blank(),
    legend.text = element_text(size = 11), legend.key.width = grid::unit(1.35, "cm"),
    plot.margin = margin(9, 13, 8, 10))
annotation_theme <- theme(
  plot.title = element_text(size = 19, face = "bold", color = "#182b3a"),
  plot.subtitle = element_text(size = 12, color = "#45515d", lineheight = 1.15),
  plot.caption = element_text(size = 10, hjust = 0, color = "#45515d", lineheight = 1.2),
  plot.background = element_rect(fill = "white", color = NA))
growth_window <- function() annotate("rect", xmin = config$fishing_start, xmax = config$fishing_end,
  ymin = -Inf, ymax = Inf, fill = "#6e7780", alpha = .065)
marker_rows <- function(x) {
  # Stagger A/C symbols to keep neighboring trajectories legible.
  selected <- (x$method_id == "A" & (x$year - min(config$years)) %% 10 == 0) |
    (x$method_id == "B" & (x$year - min(config$years)) %% 10 == 3) |
    (x$method_id == "C" & (x$year - min(config$years)) %% 10 == 5) |
    x$year == max(config$years)
  x[selected, ]
}
area_labels <- setNames(sprintf("%s\nNet growth = %.3f/year",
  c("West", "Central", "East"), config$net_growth_rate[config$areas]), config$areas)
for (name in c("regional", "observations", "truth")) {
  dat <- get(name)
  dat$area <- factor(dat$area, levels = config$areas)
  assign(name, dat)
}
x_breaks <- sort(unique(c(seq(min(config$years), max(config$years), by = 10), max(config$years))))
regional_breaks <- sort(unique(c(min(config$years), config$fishing_start, max(config$years))))

p_regional <- ggplot(regional, aes(year, estimate, color = method_id, fill = method_id,
                                   linetype = method_id, shape = method_id)) +
  growth_window() +
  geom_ribbon(aes(ymin = lower90, ymax = upper90), color = NA, alpha = .12, show.legend = FALSE) +
  geom_point(data = observations, aes(year, observation), inherit.aes = FALSE,
    color = "#879097", alpha = .60, size = 1.45) +
  geom_line(linewidth = 1.05) +
  geom_line(data = truth, aes(year, biomass), inherit.aes = FALSE,
    color = "#202020", linewidth = .85, linetype = "dotted") +
  geom_point(data = marker_rows(regional), size = 2.25, stroke = .35) +
  facet_wrap(~area, nrow = 1, scales = "free_y", labeller = as_labeller(area_labels)) +
  common_scales() + guides(color = "none", linetype = "none", shape = "none") +
  scale_x_continuous(breaks = regional_breaks) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .045))) +
  labs(title = "A. Regional biomass: stable West; growing Central and East",
       subtitle = "Gray points: shared survey observations | Black dotted: known truth | Colored bands: conditional 90% intervals",
       x = NULL, y = "Regional relative biomass") + base_theme
p_total <- ggplot(total, aes(year, estimate, color = method_id, fill = method_id,
                             linetype = method_id, shape = method_id)) +
  growth_window() +
  geom_ribbon(aes(ymin = lower90, ymax = upper90), color = NA, alpha = .10, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  geom_line(data = truth_total, aes(year, biomass), inherit.aes = FALSE,
    color = "#202020", linewidth = 1.0, linetype = "dotted") +
  geom_point(data = marker_rows(total), size = 2.6, stroke = .4) +
  common_scales() + scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .035))) +
  labs(title = "B. Total biomass: all three estimation methods applied to the same observations",
       subtitle = "Line styles and symbols identify each method; the black dotted curve is the increasing true total",
       x = "Year", y = "Total relative biomass") + base_theme
figure1 <- (p_regional / p_total) + plot_layout(heights = c(1.05, 1), guides = "collect") +
  plot_annotation(title = "Scenario 4 | Estimating stable and growing regional biomass",
    subtitle = sprintf("One shared realization | Observation CV = %.0f%% | Zero movement | Growth regime: %d-%d",
                       100 * config$observation_cv, config$fishing_start, config$fishing_end),
    caption = paste(
      "Gray background marks the growth regime. Recruitment balances losses in the West; lower fishing and higher recruitment raise Central and East biomass.",
      "Regional panels use separate vertical scales. Colored bands describe individual years conditional on fitted process parameters.",
      "Band widths exclude uncertainty in the estimated process covariance. Methods A and C sum regional exp(log-state means); B fits summed observations.",
      "This figure describes one shared realization.", sep = "\n"),
    theme = annotation_theme) & theme(legend.position = "top")
ggsave(file.path(destination, "growth_estimation_comparison.png"), figure1,
       width = 14, height = 10.3, dpi = 200, bg = "white")
ggsave(file.path(destination, "growth_estimation_comparison.pdf"), figure1,
       width = 14, height = 10.3, bg = "white")

changes$area <- factor(changes$area, levels = c(config$areas, "total"))
change_truth <- unique(changes[, c("area", "true_change")])
changes$display_method <- factor(changes$method_id, levels = c("C", "B", "A", "Truth"))
change_truth$display_method <- factor("Truth", levels = c("C", "B", "A", "Truth"))
p_changes <- ggplot(changes, aes(estimated_change, display_method, color = method_id, shape = method_id)) +
  geom_vline(xintercept = 0, color = "#c5cbd0", linewidth = .6) +
  geom_vline(data = change_truth, aes(xintercept = true_change), inherit.aes = FALSE,
    linetype = "dotted", color = "#383838", linewidth = .8) +
  geom_point(size = 3.3) +
  geom_point(data = change_truth, aes(true_change, display_method), inherit.aes = FALSE,
    shape = 18, size = 3.8, color = "#202020") +
  facet_wrap(~area, nrow = 1, scales = "free_x",
    labeller = as_labeller(c(western = "West", central = "Central", eastern = "East", total = "Total"))) +
  common_scales() +
  scale_y_discrete(drop = FALSE, labels = c(A = "A", B = "B", C = "C", Truth = "Truth")) +
  scale_x_continuous(expand = expansion(mult = c(.20, .20)), n.breaks = 3) +
  labs(title = sprintf("A. Change from %d to %d: estimate compared with known growth",
                      config$fishing_start, config$fishing_end),
       subtitle = "Black diamonds and dotted guides: true change | Each panel uses its own horizontal scale | B estimates the total only",
       x = "Change in relative biomass (end minus start)", y = NULL) + base_theme +
  theme(legend.position = "none", panel.grid.major.x = element_line(color = "#e7e7e7"),
        panel.grid.major.y = element_blank())
p_error <- ggplot(total, aes(year, relative_error_pct, color = method_id,
                             linetype = method_id, shape = method_id)) +
  growth_window() + geom_hline(yintercept = 0, linetype = "dotted", color = "#202020", linewidth = .9) +
  geom_line(linewidth = 1.15) + geom_point(data = marker_rows(total), size = 2.5) +
  common_scales() + scale_x_continuous(breaks = x_breaks) +
  labs(title = "B. Error in total biomass through time",
       subtitle = "Positive values indicate overestimation; negative values indicate underestimation of the true total",
       x = "Year", y = "Relative error (%)") + base_theme
rmse_text <- paste(sprintf("%s %.3f", performance$method_id, performance$fishing_period_rmse), collapse = " | ")
figure2 <- p_changes / p_error + plot_layout(heights = c(.9, 1.1)) +
  plot_annotation(title = "Scenario 4 | Recovery of regional growth and total biomass",
    subtitle = sprintf("Growth-period total RMSE (%d-%d): %s", config$fishing_start + 1L,
                       config$fishing_end, rmse_text),
    caption = paste(
      "Upper panels show differences between fitted endpoint biomass values. Intervals for these changes require covariance across years.",
      "Lower panel reports 100 x (estimate - truth) / truth for each year. The zero reference indicates exact recovery of total biomass.",
      "RMSE is the root mean squared error in relative-biomass units. These diagnostics describe a single shared realization.", sep = "\n"),
    theme = annotation_theme)
ggsave(file.path(destination, "growth_performance.png"), figure2,
       width = 14, height = 9.7, dpi = 200, bg = "white")
ggsave(file.path(destination, "growth_performance.pdf"), figure2,
       width = 14, height = 9.7, bg = "white")
cat("Saved two figures in PNG and PDF format to", destination, "\n")
