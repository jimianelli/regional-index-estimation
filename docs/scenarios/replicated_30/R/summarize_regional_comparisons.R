# Paired regional performance contrasts and endpoint changes from the saved
# 30-replicate results. This script neither fits models nor changes summaries.
source("config.R")
regional <- read.csv("output/replicate_regional.csv", stringsAsFactors = FALSE)
endpoint <- read.csv("output/endpoint_changes.csv", stringsAsFactors = FALSE)
annual <- read.csv("output/regional_annual.csv", stringsAsFactors = FALSE)
metrics <- c("regional_rmspe_pct", "endpoint_rmspe_initial", "stable_mean_abs_change_pct")
paired <- list()
for (s in scenarios$scenario_id) {
  A <- regional[regional$scenario_id == s & regional$method == "A", ]
  C <- regional[regional$scenario_id == s & regional$method == "C", ]
  A <- A[order(A$replicate), ]; C <- C[match(A$replicate, C$replicate), ]
  stopifnot(identical(A$replicate, 1:30), identical(C$replicate, 1:30))
  for (metric in metrics) {
    x <- C[[metric]] - A[[metric]]
    se <- sd(x) / sqrt(length(x)); half <- qt(.975, length(x) - 1) * se
    paired[[paste(s, metric)]] <- data.frame(scenario_id = s,
      scenario = scenarios$scenario[scenarios$scenario_id == s],
      contrast = "C minus A", metric = metric, mean_difference = mean(x),
      mcse = se, lower = mean(x) - half, upper = mean(x) + half,
      C_lower_count = sum(x < -1e-10), ties = sum(abs(x) <= 1e-10), n = length(x))
  }
}
paired <- do.call(rbind, paired)

summary <- lapply(split(endpoint,
  interaction(endpoint$scenario_id, endpoint$method, endpoint$area, drop = TRUE)), function(d) {
  stopifnot(nrow(d) == 30L, identical(sort(d$replicate), 1:30),
    length(unique(d$true_change)) == 1L, length(unique(d$truth_start)) == 1L)
  estimate <- d$estimate_end - d$estimate_start
  true_change <- unique(d$true_change)
  error <- 100 * (estimate - true_change) / d$truth_start
  estimate_se <- sd(estimate) / sqrt(30)
  error_se <- sd(error) / sqrt(30)
  critical <- qt(.975, 29)
  data.frame(scenario_id = d$scenario_id[1], scenario = d$scenario[1],
    method = d$method[1], area = d$area[1], year_start = d$year_start[1],
    year_end = d$year_end[1], truth_start = d$truth_start[1],
    truth_end = d$truth_end[1], true_change = true_change,
    estimated_change_mean = mean(estimate), estimated_change_mcse = estimate_se,
    estimated_change_lower = mean(estimate) - critical * estimate_se,
    estimated_change_upper = mean(estimate) + critical * estimate_se,
    error_pct_initial_mean = mean(error), error_pct_initial_mcse = error_se,
    error_pct_initial_lower = mean(error) - critical * error_se,
    error_pct_initial_upper = mean(error) + critical * error_se,
    recovered_change_pct = if (abs(true_change) > 1e-12) 100 * mean(estimate) / true_change else NA_real_,
    stable = abs(true_change) <= 1e-12, n = 30)
})
summary <- do.call(rbind, summary)

# Independently verify endpoint inputs against annual estimates and truth.
key <- function(d) paste(d$scenario_id, d$method, d$replicate, d$area, d$year, sep = ":")
annual_key <- key(annual)
starts <- endpoint; starts$year <- starts$year_start
ends <- endpoint; ends$year <- ends$year_end
start_index <- match(key(starts), annual_key); end_index <- match(key(ends), annual_key)
stopifnot(!anyNA(start_index), !anyNA(end_index),
  max(abs(endpoint$estimate_start - annual$estimate[start_index])) < 1e-12,
  max(abs(endpoint$estimate_end - annual$estimate[end_index])) < 1e-12,
  max(abs(endpoint$truth_start - annual$truth[start_index])) < 1e-12,
  max(abs(endpoint$truth_end - annual$truth[end_index])) < 1e-12,
  nrow(paired) == 12L, nrow(summary) == 24L,
  all(is.finite(paired$mean_difference)), all(is.finite(summary$estimated_change_mean)))
# Differences of group means equal means of the paired differences.
for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  a <- regional[regional$scenario_id == row$scenario_id & regional$method == "A", row$metric]
  c <- regional[regional$scenario_id == row$scenario_id & regional$method == "C", row$metric]
  stopifnot(abs(row$mean_difference - (mean(c) - mean(a))) < 1e-10)
}
write.csv(paired, "output/paired_regional_differences.csv", row.names = FALSE)
write.csv(summary, "output/endpoint_summary.csv", row.names = FALSE)
cat("PASS: 12 paired regional contrasts and 24 endpoint summaries, each based on 30 independent replicates.\n")
print(paired, row.names = FALSE)
print(summary[summary$scenario == "redistribution" | summary$stable, ], row.names = FALSE)
