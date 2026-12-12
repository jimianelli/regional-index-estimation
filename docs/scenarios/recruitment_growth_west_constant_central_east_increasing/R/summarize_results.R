# Run from the scenario directory after native and joint interval calculations.
# This script reads saved results; it performs no simulation or fitting.
# For compatibility with Scenario 3, fishing_period_rmse and pre_fishing_rmse
# retain their CSV names. Here they describe the post-2000 growth regime and
# the preceding stable period, respectively.
source("config.R")
dir.create("output", showWarnings = FALSE)

method_labels <- c(A = "A: fit areas, then sum",
                   B = "B: sum surveys, then fit",
                   C = "C: joint covariance REMA")
truth <- read.csv("data/truth.csv")
if ("replicate" %in% names(truth)) {
  truth <- subset(truth, replicate == config$plot_replicate)
}
truth <- truth[, c("year", "area", "biomass")]
stopifnot(!anyDuplicated(truth[, c("year", "area")]))
total_truth <- aggregate(biomass ~ year, truth, sum)
names(total_truth)[2] <- "truth"
joint <- readRDS("appendix_covariance/output/correlated_rema_fit.rds")
native <- read.csv("output/replicate_01_conditional_state_uncertainty.csv")
native <- subset(native, series %in% config$areas)

regional <- rbind(
  data.frame(year = native$year, area = native$series,
    estimate = native$native_estimate,
    log_mean = native$conditional_log_mean,
    log_variance = native$conditional_log_variance, method_id = "A"),
  data.frame(joint$states[, c("year", "area", "estimate", "log_mean", "log_variance")],
    method_id = "C"))
regional$method <- unname(method_labels[regional$method_id])
regional$lower90 <- exp(regional$log_mean - qnorm(.95) * sqrt(regional$log_variance))
regional$upper90 <- exp(regional$log_mean + qnorm(.95) * sqrt(regional$log_variance))
regional <- merge(regional, truth, by = c("year", "area"))
names(regional)[names(regional) == "biomass"] <- "truth"
regional$error <- regional$estimate - regional$truth
regional$relative_error_pct <- 100 * regional$error / regional$truth
regional$truth_inside90 <- with(regional, lower90 <= truth & truth <= upper90)
regional <- regional[order(regional$method_id,
                           match(regional$area, config$areas), regional$year), ]

native_total <- read.csv("output/replicate_01_intervals90.csv")
native_total$method_id <- substr(native_total$method, 1, 1)
joint_total <- read.csv("appendix_covariance/output/joint_total_intervals90.csv")
joint_total$method_id <- "C"
total_columns <- c("year", "estimate", "lower90", "upper90", "method_id")
total <- rbind(native_total[, total_columns], joint_total[, total_columns])
total$method <- unname(method_labels[total$method_id])
total <- merge(total, total_truth, by = "year")
total$error <- total$estimate - total$truth
total$relative_error_pct <- 100 * total$error / total$truth
total$truth_inside90 <- with(total, lower90 <= truth & truth <= upper90)
total <- total[order(total$method_id, total$year), ]
stopifnot(nrow(regional) == 2L * length(config$areas) * length(config$years),
          nrow(total) == 3L * length(config$years),
          !anyDuplicated(regional[, c("year", "area", "method_id")]),
          !anyDuplicated(total[, c("year", "method_id")]),
          all(is.finite(as.matrix(regional[, c("estimate", "lower90", "upper90")]))),
          all(is.finite(as.matrix(total[, c("estimate", "lower90", "upper90")]))),
          all(regional$lower90 < regional$upper90),
          all(total$lower90 < total$upper90))

rmse <- function(x) sqrt(mean(x^2))
performance <- function(x) {
  terminal <- x[x$year == max(config$years), ]
  data.frame(method_id = x$method_id[1], method = x$method[1],
    mean_relative_error_pct = mean(x$relative_error_pct),
    rmse = rmse(x$error),
    fishing_period_rmse = rmse(x$error[x$year > config$fishing_start &
                                       x$year <= config$fishing_end]),
    pre_fishing_rmse = rmse(x$error[x$year <= config$fishing_start]),
    terminal_truth = terminal$truth,
    terminal_estimate = terminal$estimate,
    terminal_error_pct = terminal$relative_error_pct,
    years_containing_truth = sum(x$truth_inside90),
    years_evaluated = nrow(x),
    mean_interval_width = mean(x$upper90 - x$lower90))
}
total_performance <- do.call(rbind, lapply(split(total, total$method_id), performance))

# Endpoint changes are point-estimate contrasts. Pointwise bands do not give
# intervals for these contrasts: those also require covariance across years.
change <- function(x) {
  start <- x[x$year == config$fishing_start, ]
  end <- x[x$year == config$fishing_end, ]
  stopifnot(nrow(start) == 1L, nrow(end) == 1L)
  data.frame(method_id = x$method_id[1], method = x$method[1], area = x$area[1],
    year_start = config$fishing_start, year_end = config$fishing_end,
    truth_start = start$truth, truth_end = end$truth,
    estimate_start = start$estimate, estimate_end = end$estimate,
    true_change = end$truth - start$truth,
    estimated_change = end$estimate - start$estimate,
    change_error = (end$estimate - start$estimate) - (end$truth - start$truth))
}
regional_groups <- split(regional, interaction(regional$method_id, regional$area, drop = TRUE))
regional_changes <- do.call(rbind, lapply(regional_groups, change))
regional_performance <- do.call(rbind, lapply(regional_groups, function(x) {
  out <- performance(x)
  out$area <- x$area[1]
  out
}))
regional_performance <- merge(regional_performance,
  regional_changes[, c("method_id", "area", "year_start", "year_end", "true_change",
                       "estimated_change", "change_error")], by = c("method_id", "area"))
regional_performance <- regional_performance[order(regional_performance$method_id,
  match(regional_performance$area, config$areas)), ]
total_changes <- do.call(rbind, lapply(split(total, total$method_id), function(x) {
  x$area <- "total"
  change(x)
}))
endpoint_changes <- rbind(regional_changes, total_changes)
endpoint_changes <- endpoint_changes[order(match(endpoint_changes$area, c(config$areas, "total")),
                                         endpoint_changes$method_id), ]
regional_overall <- do.call(rbind, lapply(split(regional, regional$method_id), function(x) {
  data.frame(method_id = x$method_id[1], method = x$method[1],
    rmse = rmse(x$error),
    fishing_period_rmse = rmse(x$error[x$year > config$fishing_start & x$year <= config$fishing_end]),
    pre_fishing_rmse = rmse(x$error[x$year <= config$fishing_start]),
    mean_relative_error_pct = mean(x$relative_error_pct),
    area_years_containing_truth = sum(x$truth_inside90), area_years_evaluated = nrow(x))
}))

# Internal consistency: totals A and C are sums of their regional point estimates.
for (id in c("A", "C")) {
  summed <- aggregate(estimate ~ year, subset(regional, method_id == id), sum)
  checked <- merge(summed, subset(total, method_id == id), by = "year")
  stopifnot(max(abs(checked$estimate.x - checked$estimate.y)) < 1e-9)
}
outputs <- list(regional_plot_data = regional, total_plot_data = total,
  total_performance = total_performance, regional_performance = regional_performance,
  regional_overall_performance = regional_overall, endpoint_changes = endpoint_changes)
for (name in names(outputs)) {
  write.csv(outputs[[name]], file.path("output", paste0(name, ".csv")), row.names = FALSE)
}
print(total_performance, row.names = FALSE)
print(endpoint_changes[, c("method_id", "area", "true_change", "estimated_change", "change_error")],
      row.names = FALSE)
