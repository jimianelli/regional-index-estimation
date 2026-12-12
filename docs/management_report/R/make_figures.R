#!/usr/bin/env Rscript
# Management figures drawn only from the completed, saved 30-replicate study.
# Run from management_report: Rscript R/make_figures.R
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = FALSE)
script_arg <- args[grepl("^--file=", args)]
script_path <- normalizePath(sub("^--file=", "", script_arg[1]))
report_dir <- dirname(dirname(script_path))
study_dir <- dirname(report_dir)
source_dir <- file.path(study_dir, "scenarios", "replicated_30")
figure_dir <- file.path(report_dir, "figures")
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

truth <- read.csv(file.path(source_dir, "data", "truth.csv"))
total_summary <- read.csv(file.path(source_dir, "output", "total_summary.csv"))
regional_summary <- read.csv(file.path(source_dir, "output", "regional_summary.csv"))
rep_total <- read.csv(file.path(source_dir, "output", "replicate_total.csv"))
rep_regional <- read.csv(file.path(source_dir, "output", "replicate_regional.csv"))
endpoints <- read.csv(file.path(source_dir, "output", "endpoint_changes.csv"))

scenario_levels <- c("baseline", "redistribution", "depletion", "growth")
scenario_labels <- c("1. Stable biomass", "2. Redistribution", "3. Regional depletion", "4. Regional growth")
method_labels <- c(A = "Separate regions", B = "Combined survey", C = "Linked regions\n(covariance)")
method_colors <- c(A = "#0072B2", B = "#252525", C = "#D55E00")
method_shapes <- c(A = 17, B = 15, C = 16)
scenario_factor <- function(x) factor(x, levels = scenario_levels, labels = scenario_labels)

theme_management <- function() {
  theme_minimal(base_size = 13, base_family = "sans") +
    theme(plot.title = element_text(size = 19, face = "bold", color = "#172D3B", margin = margin(b = 9)),
          plot.subtitle = element_text(size = 12, color = "#394B57", margin = margin(b = 18)),
          plot.title.position = "plot", plot.caption.position = "plot",
          plot.caption = element_text(size = 10.5, hjust = 0, color = "#394B57", margin = margin(t = 14)),
          axis.title = element_text(size = 12.5), axis.text = element_text(color = "#23343F", size = 11.5),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "#E2E7EA"),
          strip.text = element_text(face = "bold", size = 13, color = "#172D3B", hjust = 0),
          strip.background = element_rect(fill = "#EEF2F4", color = NA),
          panel.spacing = grid::unit(1.3, "lines"),
          legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 12), legend.key.width = grid::unit(1.7, "lines"),
          plot.margin = margin(18, 20, 14, 16))
}

save_figure <- function(plot, name, width, height) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), plot, width = width,
         height = height, units = "in", dpi = 220, bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot, width = width,
         height = height, units = "in", device = grDevices::cairo_pdf, bg = "white")
}

# Validate every plotted mean and Monte Carlo interval against replicate records.
checks <- data.frame(check = character(), maximum_error = numeric(), passed = logical())
validate_summaries <- function(saved, replicates, metric, expected_rows) {
  s <- saved[saved$metric == metric, ]
  stopifnot(nrow(s) == expected_rows, all(s$n == 30))
  err <- numeric()
  for (i in seq_len(nrow(s))) {
    d <- replicates[replicates$scenario == s$scenario[i] & replicates$method == s$method[i], ]
    stopifnot(nrow(d) == 30, identical(sort(d$replicate), 1:30))
    values <- d[[metric]]
    expected_mean <- mean(values)
    expected_se <- sd(values) / sqrt(30)
    expected_limits <- expected_mean + c(-1, 1) * qt(.975, 29) * expected_se
    err <- c(err, abs(s$mean[i] - expected_mean), abs(s$mcse[i] - expected_se),
             abs(s$lower[i] - expected_limits[1]), abs(s$upper[i] - expected_limits[2]))
  }
  checks <<- rbind(checks, data.frame(check = metric, maximum_error = max(err), passed = max(err) < 1e-10))
  stopifnot(max(err) < 1e-10)
  s
}
total <- validate_summaries(total_summary, rep_total, "rmspe_pct", 12)
stable <- validate_summaries(regional_summary, rep_regional, "stable_mean_abs_change_pct", 8)
stopifnot(nrow(truth) == 4 * 47 * 3, all(truth$biomass > 0))
truth_totals <- aggregate(biomass ~ scenario + year, truth, sum)
stopifnot(all(truth_totals$biomass[truth_totals$year == 1980] == 3))
final_totals <- setNames(truth_totals$biomass[truth_totals$year == 2026],
                        truth_totals$scenario[truth_totals$year == 2026])
stopifnot(identical(as.numeric(round(final_totals[scenario_levels], 1)), c(3, 3, 1.6, 9.5)))
checks <- rbind(checks, data.frame(check = "true biomass panel labels", maximum_error = 0, passed = TRUE))
stopifnot(all(endpoints$true_change[endpoints$stable] == 0))
expected_stable_counts <- c(baseline = 3, redistribution = 1, depletion = 1, growth = 1)
for (s in scenario_levels) {
  d <- endpoints[endpoints$scenario == s & endpoints$stable, ]
  stopifnot(all(table(d$replicate, d$method) == expected_stable_counts[s]))
}
checks <- rbind(checks, data.frame(check = "stable endpoints and regional multiplicity", maximum_error = 0, passed = TRUE))

# Figure 1: separate marker years keep all three coincident baseline trajectories visible.
truth$pattern <- factor(truth$scenario, levels = scenario_levels,
  labels = c("1. Stable biomass\nTotal stays at 3.0", "2. Redistribution\nTotal stays at 3.0",
             "3. Regional depletion\nTotal falls from 3.0 to 1.6", "4. Regional growth\nTotal rises from 3.0 to 9.5"))
truth$region <- factor(truth$area, levels = c("western", "central", "eastern"),
                       labels = c("West", "Central", "East"))
marker_years <- list(western = c(1983, 1993, 2003, 2013, 2023),
                     central = c(1986, 1996, 2006, 2016, 2026),
                     eastern = c(1980, 1990, 2000, 2010, 2020))
marks <- truth[vapply(seq_len(nrow(truth)), function(i) truth$year[i] %in% marker_years[[truth$area[i]]], logical(1)), ]
limits <- data.frame(pattern = levels(truth$pattern), year = 1980, biomass = c(1.65, 1.65, 1.65, 6.6))
region_colors <- c(West = "#7B3294", Central = "#007F73", East = "#D55E00")
p_truth <- ggplot(truth, aes(year, biomass, color = region, linetype = region)) +
  geom_blank(data = limits, aes(year, biomass), inherit.aes = FALSE) +
  geom_vline(xintercept = 2000, color = "#A8B1B7", linetype = "dotted", linewidth = .5) +
  geom_line(linewidth = .95) +
  geom_point(data = marks, aes(shape = region), size = 2.8) +
  facet_wrap(~pattern, ncol = 2, scales = "free_y") +
  scale_color_manual(values = region_colors) +
  scale_linetype_manual(values = c(West = "dashed", Central = "dotdash", East = "solid")) +
  scale_shape_manual(values = c(West = 15, Central = 17, East = 16)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .02))) +
  scale_x_continuous(breaks = c(1980, 2000, 2010, 2026), expand = expansion(mult = c(.01, .02))) +
  labs(title = "Four possible patterns of regional biomass",
       subtitle = "Known truth in the simulations. Each region starts at 1.0; patterns diverge after 2000.",
       x = "Year", y = "Regional biomass (relative to its initial level)",
       caption = "Vertical scales differ to show each pattern clearly. In the stable case, all three lines coincide.\nTotal biomass is the sum across regions; values in panel headings are rounded.") +
  theme_management() + theme(panel.grid.major.x = element_blank(), legend.margin = margin(t = 8))
save_figure(p_truth, "operating_patterns", 11, 7.8)

# Figure 2: all panels share the same error scale; point labels are means.
total$pattern <- scenario_factor(total$scenario)
total$method <- factor(total$method, levels = c("C", "B", "A"))
p_total <- ggplot(total, aes(mean, method, color = method, shape = method)) +
  geom_segment(aes(x = lower, xend = upper, yend = method), linewidth = 1.1) +
  geom_point(size = 3.4) +
  geom_text(aes(x = upper + .18, label = sprintf("%.1f%%", mean)), hjust = 0,
            size = 3.7, color = "#23343F", show.legend = FALSE) +
  facet_wrap(~pattern, ncol = 2) +
  scale_color_manual(values = method_colors, guide = "none") +
  scale_shape_manual(values = method_shapes, guide = "none") +
  scale_y_discrete(labels = method_labels, expand = expansion(add = .6)) +
  scale_x_continuous(limits = c(0, 10), breaks = seq(0, 10, 2), labels = function(x) paste0(x, "%")) +
  labs(title = "How accurately did each method estimate total biomass?",
       subtitle = "Smaller errors are better. Each point summarizes 30 simulated survey datasets.",
       x = "Average time-series error score (%)", y = NULL,
       caption = "The percentage error score gives larger misses more weight (root mean squared percentage error).\nBars: 95% intervals for uncertainty in the mean across 30 simulations, separate from biomass uncertainty bands.") +
  theme_management() + theme(panel.grid.major.y = element_blank())
save_figure(p_total, "total_accuracy", 11.6, 7.2)

# Figure 3: absolute endpoint changes in regions whose true biomass stayed constant.
stable$y_base <- match(stable$scenario, rev(scenario_levels))
stable$y <- stable$y_base + ifelse(stable$method == "A", .15, -.15)
stable_labels <- c("4. Regional growth\nWest only · 2000–2026",
                   "3. Regional depletion\nEast only · 2000–2026",
                   "2. Redistribution\nCentral only · 2000–2010",
                   "1. Stable biomass\nAverage of 3 regions · 2000–2026")
p_stable <- ggplot(stable, aes(mean, y, color = method, shape = method)) +
  geom_vline(xintercept = 0, color = "#46535B", linetype = "dashed", linewidth = .5) +
  geom_hline(yintercept = c(1.5, 2.5, 3.5), color = "#E2E7EA", linewidth = .45) +
  geom_segment(aes(x = lower, xend = upper, yend = y), linewidth = 1.1) +
  geom_point(size = 3.4) +
  geom_text(aes(x = upper + .25, label = sprintf("%.1f%%", mean)), hjust = 0,
            size = 3.8, color = "#23343F", show.legend = FALSE) +
  scale_color_manual(values = method_colors[c("A", "C")], breaks = c("A", "C"),
                     labels = c("Separate regions", "Linked regions (covariance)")) +
  scale_shape_manual(values = method_shapes[c("A", "C")], breaks = c("A", "C"),
                     labels = c("Separate regions", "Linked regions (covariance)")) +
  scale_y_continuous(breaks = 1:4, labels = stable_labels, limits = c(.5, 4.5), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-.3, 16.3), breaks = c(0, 5, 10, 15), labels = function(x) paste0(x, "%")) +
  labs(title = "How much change was inferred in regions that stayed stable?",
       subtitle = "True change was zero. Smaller apparent changes are better.",
       x = "Mean absolute apparent change (% of initial regional biomass)", y = NULL,
       caption = "Points average 30 simulations; bars show 95% intervals for uncertainty in each mean.\nThe combined-survey method estimates total biomass and provides no regional change estimate.") +
  theme_management() + theme(panel.grid.major.y = element_blank(), legend.position = "top",
                            legend.justification = "left", legend.margin = margin(b = 12))
save_figure(p_stable, "stable_region_changes", 11.6, 6.8)

write.csv(checks, file.path(figure_dir, "figure_validation.csv"), row.names = FALSE)
stopifnot(all(checks$passed))
cat("Created 3 PNG and 3 PDF figures. All saved summary checks passed.\n")
