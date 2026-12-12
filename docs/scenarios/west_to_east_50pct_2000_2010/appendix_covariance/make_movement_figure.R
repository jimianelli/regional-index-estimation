# Run from the scenario directory after compute_joint_intervals.R.
# Compare saved estimates only: no simulations, optimization or fit changes.
library(ggplot2)
library(patchwork)
destination <- "appendix_covariance/output"
joint <- readRDS(file.path(destination, "correlated_rema_fit.rds"))
observations <- read.csv("data/area_observations.csv")
truth <- read.csv("data/truth.csv")
native <- read.csv("output/replicate_01_conditional_state_uncertainty.csv")
native <- subset(native, series != "combined")
independent_label <- "A: independent regional fits"
joint_label <- "C: covariance regional fit"
area_estimates <- rbind(
  data.frame(year = native$year, area = native$series,
    estimate = native$native_estimate,
    log_mean = native$conditional_log_mean,
    log_variance = native$conditional_log_variance, method = independent_label),
  data.frame(joint$states[, c("year", "area", "estimate", "log_mean", "log_variance")],
    method = joint_label))
area_estimates$lower90 <- exp(area_estimates$log_mean - qnorm(.95) * sqrt(area_estimates$log_variance))
area_estimates$upper90 <- exp(area_estimates$log_mean + qnorm(.95) * sqrt(area_estimates$log_variance))
area_estimates <- merge(area_estimates, truth[, c("year", "area", "biomass")], by = c("year", "area"))
area_estimates <- area_estimates[order(area_estimates$method, area_estimates$area, area_estimates$year), ]
metrics <- do.call(rbind, lapply(split(area_estimates, area_estimates$method), function(x) {
  at <- function(area, year) x$estimate[x$area == area & x$year == year]
  loss <- at("western", 2000) - at("western", 2010)
  gain <- at("eastern", 2010) - at("eastern", 2000)
  central <- at("central", 2010) - at("central", 2000)
  movement_years <- x$year >= 2000 & x$year <= 2010
  data.frame(method = x$method[1], western_loss = loss, eastern_gain = gain,
    central_change = central, average_recovered_transfer = (loss + gain) / 2,
    transfer_recovered_pct = 100 * (loss + gain), total_change = gain - loss + central,
    all_years_regional_rmse = sqrt(mean((x$estimate - x$biomass)^2)),
    movement_years_regional_rmse = sqrt(mean((x$estimate[movement_years] - x$biomass[movement_years])^2)))
}))
write.csv(metrics, file.path(destination, "movement_recovery_metrics.csv"), row.names = FALSE)
write.csv(area_estimates, file.path(destination, "movement_regional_plot_data.csv"), row.names = FALSE)

old_total <- subset(read.csv("output/replicate_01_intervals90.csv"), grepl("^A", method))
new_total <- read.csv(file.path(destination, "joint_total_intervals90.csv"))
total <- rbind(data.frame(old_total[, c("year", "estimate", "lower90", "upper90")], method = independent_label),
               data.frame(new_total[, c("year", "estimate", "lower90", "upper90")], method = joint_label))
stopifnot(nrow(area_estimates) == 282L, nrow(total) == 94L,
          all(total$lower90 < total$upper90), all(is.finite(as.matrix(total[, 2:4]))))
write.csv(total, file.path(destination, "movement_total_plot_data.csv"), row.names = FALSE)

a <- metrics[metrics$method == independent_label, ]
c <- metrics[metrics$method == joint_label, ]
area_names <- c(western = sprintf("Western\nLoss: A %.3f | C %.3f | truth 0.500", a$western_loss, c$western_loss),
                central = sprintf("Central\nChange: A %.3f | C %.3f | truth 0.000", a$central_change, c$central_change),
                eastern = sprintf("Eastern\nGain: A %.3f | C %.3f | truth 0.500", a$eastern_gain, c$eastern_gain))
for (name in c("area_estimates", "observations", "truth")) {
  dat <- get(name)
  dat$area <- factor(dat$area, levels = c("western", "central", "eastern"))
  assign(name, dat)
}
colors <- c("A: independent regional fits" = "#D55E00", "C: covariance regional fit" = "#7B3294")
window <- function() annotate("rect", xmin = 2000, xmax = 2010, ymin = -Inf, ymax = Inf,
                              fill = "#737b82", alpha = .10)
base_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11, lineheight = 1.15),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "#45515d", size = 10.5),
    legend.position = "top", legend.title = element_blank(),
    plot.margin = margin(9, 16, 8, 8))
p_area <- ggplot(area_estimates, aes(year, estimate, color = method, fill = method)) +
  window() + geom_ribbon(aes(ymin = lower90, ymax = upper90), color = NA, alpha = .12) +
  geom_point(data = observations, aes(year, observation), inherit.aes = FALSE,
    size = 1.4, color = "#7c858b", alpha = .60) +
  geom_line(linewidth = 1) +
  geom_line(data = truth, aes(year, biomass), inherit.aes = FALSE,
    color = "#161d25", linetype = "dashed", linewidth = .8) +
  facet_wrap(~area, nrow = 1, labeller = as_labeller(area_names)) +
  scale_color_manual(values = colors) + scale_fill_manual(values = colors) +
  scale_x_continuous(breaks = c(1980, 2000, 2010, 2026)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .07))) +
  labs(title = "Recovery of regional biomass trajectories",
    subtitle = "Gray points: shared surveys | Black dashed: truth | Shading: conditional 90% bands | Strip values: changes from 2000 to 2010",
    x = NULL, y = "Regional relative biomass") + base_theme
p_total <- ggplot(total, aes(year, estimate, color = method, fill = method)) +
  window() + geom_ribbon(aes(ymin = lower90, ymax = upper90), color = NA, alpha = .13) +
  geom_line(aes(y = lower90), linetype = "dotted", linewidth = .4) +
  geom_line(aes(y = upper90), linetype = "dotted", linewidth = .4) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 3, color = "#161d25", linetype = "dashed", linewidth = .8) +
  scale_color_manual(values = colors) + scale_fill_manual(values = colors) +
  scale_x_continuous(breaks = c(1980, 1990, 2000, 2010, 2020, 2026)) +
  labs(title = "Estimated total biomass from the same regional fits",
    subtitle = "Black dashed: constant true total = 3 | Both totals sum regional exp(log-state means)",
    x = "Year", y = "Total relative biomass") + base_theme + theme(legend.position = "none")
figure <- p_area / p_total + plot_layout(heights = c(1.10, 1)) +
  plot_annotation(title = "Does regional covariance improve recovery of redistribution?",
    subtitle = sprintf("One realization | True west-to-east transfer: 0.500 | Average recovered transfer: A %.3f (%.1f%%), C %.3f (%.1f%%)",
      a$average_recovered_transfer, a$transfer_recovered_pct,
      c$average_recovered_transfer, c$transfer_recovered_pct),
    caption = paste(
      "Gray window: 2000-2010 redistribution. Recovered transfer is the average of western loss and eastern gain; these models estimate biomass, not migration rates.",
      sprintf("Covariance improves the recovered shift here, but creates a central increase of %.3f. Process covariance is rank one; this is one shared realization.", c$central_change),
      "Bands are pointwise and conditional on fitted process parameters; parameter-estimation uncertainty is omitted. Total bands integrate the appropriate lognormal sum.",
      sep = "\n"),
    theme = theme(plot.title = element_text(size = 19, face = "bold", color = "#182b3a"),
      plot.subtitle = element_text(size = 11.5, color = "#45515d"),
      plot.caption = element_text(size = 9, hjust = 0, color = "#45515d"),
      plot.background = element_rect(fill = "white", color = NA)))
ggsave(file.path(destination, "movement_recovery_comparison.png"), figure,
       width = 13, height = 9.6, dpi = 180, bg = "white")
ggsave(file.path(destination, "movement_recovery_comparison.pdf"), figure,
       width = 13, height = 9.6, bg = "white")
print(metrics, row.names = FALSE)
