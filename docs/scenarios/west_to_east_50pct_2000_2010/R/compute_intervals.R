# Conditional 90% pointwise state intervals for the displayed replicate only.
# Run from the study directory: Rscript R/compute_intervals.R
# No data simulation, optimization, model refitting, or native point-estimate change.
source("config.R")
level <- 0.90
alpha <- 1 - level
z <- qnorm(1 - alpha / 2)
rep_id <- config$plot_replicate
baseline_paths <- c(list.files("data", full.names = TRUE),
                    list.files("output/fits", full.names = TRUE),
                    "output/results.rds", "output/total_estimates.csv")
baseline_hashes <- tools::md5sum(baseline_paths)

# Exact linear-Gaussian filter and Rauch-Tung-Striebel smoother. Process SD is
# held at its saved native estimate; the zero limit also works without flooring.
# The initial prior and fixed extra CV retain the installed REMA conventions.
conditional_state <- function(y, obs_var, process_sd, initial_mean = 10,
                              initial_var = 1e6) {
  n <- length(y)
  pm <- pv <- fm <- fv <- numeric(n)
  for (i in seq_len(n)) {
    pm[i] <- if (i == 1) initial_mean else fm[i - 1]
    pv[i] <- if (i == 1) initial_var else fv[i - 1] + process_sd^2
    fm[i] <- pm[i] + pv[i] / (pv[i] + obs_var[i]) * (y[i] - pm[i])
    fv[i] <- obs_var[i] * pv[i] / (pv[i] + obs_var[i])
  }
  sm <- fm
  sv <- fv
  for (i in rev(seq_len(n - 1))) {
    gain <- fv[i] / pv[i + 1]
    sm[i] <- fm[i] + gain * (sm[i + 1] - pm[i + 1])
    sv[i] <- fv[i] + gain^2 * (sv[i + 1] - pv[i + 1])
  }
  stopifnot(all(is.finite(sv)), all(sv > 0))
  list(mean = sm, variance = sv)
}

# Gauss-Hermite rule for integration against a STANDARD NORMAL density.
# Eigenvalues of the probabilists' Hermite Jacobi matrix are the nodes;
# squared first eigenvector components give weights that sum to one.
normal_quadrature <- function(n) {
  jacobi <- matrix(0, n, n)
  jacobi[cbind(seq_len(n - 1), 2:n)] <- sqrt(seq_len(n - 1))
  jacobi <- jacobi + t(jacobi)
  e <- eigen(jacobi, symmetric = TRUE)
  list(nodes = e$values, weights = e$vectors[1, ]^2)
}

sum_lognormal_quantile <- function(p, log_mean, log_sd, rule) {
  stopifnot(length(log_mean) == 3L, length(log_sd) == 3L)
  # Integrate the largest biomass-scale uncertainty analytically in the CDF.
  # This is only a numerical ordering; the sum distribution is unchanged.
  ord <- order(exp(log_mean) * log_sd)
  log_mean <- log_mean[ord]
  log_sd <- log_sd[ord]
  pair <- as.vector(outer(exp(log_mean[1] + log_sd[1] * rule$nodes),
                          exp(log_mean[2] + log_sd[2] * rule$nodes), "+"))
  weights <- as.vector(outer(rule$weights, rule$weights))
  cdf <- function(s) {
    rem <- s - pair
    pr <- numeric(length(rem))
    ok <- rem > 0
    pr[ok] <- pnorm((log(rem[ok]) - log_mean[3]) / log_sd[3])
    sum(weights * pr)
  }
  hi <- sum(exp(log_mean + 8 * log_sd))
  uniroot(function(s) cdf(s) - p, c(0, hi), tol = 1e-11)$root
}

state_rows <- list()
for (series in c(config$areas, "combined")) {
  fit_id <- sprintf("rep%02d_%s", rep_id, series)
  fit <- readRDS(file.path("output/fits", paste0(fit_id, ".rds")))
  input <- fit$input$biomass_dat
  obs_var <- log1p((input$cv + exp(fit$input$par$log_tau_biomass))^2)
  process_sd <- exp(unname(fit$optimizer$par["log_PE"]))
  conditional <- conditional_state(log(input$biomass), obs_var, process_sd)
  zero <- conditional_state(log(input$biomass), obs_var, 0)
  # Native modes and saved point estimates remain the plotted values.
  stopifnot(max(abs(conditional$mean - fit$estimates$log_estimate)) < 1e-12)
  # Independent closed-form zero-process precision check.
  zero_variance <- 1 / (1 / 1e6 + sum(1 / obs_var))
  stopifnot(max(abs(zero$variance - zero_variance)) < 1e-12)
  state_rows[[series]] <- data.frame(replicate = rep_id, fit_id = fit_id,
    series = series, year = input$year, process_sd_held_fixed = process_sd,
    native_log_estimate = fit$estimates$log_estimate,
    native_estimate = fit$estimates$estimate,
    conditional_log_mean = conditional$mean,
    conditional_log_variance = conditional$variance,
    conditional_log_se = sqrt(conditional$variance),
    zero_process_log_se = sqrt(zero$variance),
    native_log_se = fit$estimates$se_log,
    native_to_conditional_se_ratio = fit$estimates$se_log / sqrt(conditional$variance),
    optimizer_code = fit$optimizer$convergence,
    native_pdHess = fit$pdHess)
}
states <- do.call(rbind, state_rows)
totals <- read.csv("output/total_estimates.csv")
totals <- totals[totals$replicate == rep_id, ]
rule <- normal_quadrature(60L)
check_rule <- normal_quadrature(40L)
intervals <- do.call(rbind, lapply(config$years, function(yr) {
  areas <- states[states$year == yr & states$series != "combined", ]
  combined <- states[states$year == yr & states$series == "combined", ]
  a <- vapply(c(alpha / 2, 1 - alpha / 2), sum_lognormal_quantile, numeric(1),
    log_mean = areas$conditional_log_mean, log_sd = areas$conditional_log_se,
    rule = rule)
  a_check <- vapply(c(alpha / 2, 1 - alpha / 2), sum_lognormal_quantile, numeric(1),
    log_mean = areas$conditional_log_mean, log_sd = areas$conditional_log_se,
    rule = check_rule)
  b <- exp(combined$conditional_log_mean + c(-1, 1) * z * combined$conditional_log_se)
  native <- totals[totals$year == yr, ]
  native <- native[match(c("A: fit areas, then sum", "B: sum surveys, then fit"), native$method), ]
  data.frame(replicate = rep_id, year = yr, method = native$method,
    estimate = native$estimate, lower90 = c(a[1], b[1]), upper90 = c(a[2], b[2]),
    truth = native$truth, truth_inside90 = c(a[1], b[1]) <= native$truth &
      c(a[2], b[2]) >= native$truth,
    interval_level = level, pointwise = TRUE, process_variance_uncertainty = FALSE,
    method_detail = c("Sum of independent conditional lognormals; 60-node quadrature",
                      "Exponentiated exact conditional Gaussian log-state quantiles"),
    quadrature_40_vs_60_max_difference = c(max(abs(a - a_check)), 0))
}))
stopifnot(nrow(intervals) == 94L, all(intervals$lower90 < intervals$upper90),
          max(intervals$quadrature_40_vs_60_max_difference) < 1e-8,
          identical(unname(baseline_hashes), unname(tools::md5sum(baseline_paths))))
summary_rows <- do.call(rbind, lapply(split(intervals, intervals$method), function(x) {
  terminal <- x[x$year == max(config$years), ]
  data.frame(replicate = rep_id, method = x$method[1],
    lower90_min = min(x$lower90), lower90_max = max(x$lower90),
    upper90_min = min(x$upper90), upper90_max = max(x$upper90),
    terminal_estimate = terminal$estimate, terminal_lower90 = terminal$lower90,
    terminal_upper90 = terminal$upper90,
    years_enclosing_truth = sum(x$truth_inside90), years_displayed = nrow(x))
}))
write.csv(states, "output/replicate_01_conditional_state_uncertainty.csv", row.names = FALSE)
write.csv(intervals, "output/replicate_01_intervals90.csv", row.names = FALSE)
write.csv(summary_rows, "output/replicate_01_intervals90_summary.csv", row.names = FALSE)
writeLines(c("Conditional 90% pointwise intervals: PASS",
  "No simulations, new fits, or native point-estimate changes.",
  "Exact Gaussian smoothing with each saved fitted process SD held fixed.",
  "Native initial prior N(10,1000^2) and extra CV=1e-7 retained.",
  "A: equal-tailed distribution of a sum of three independent conditional lognormals.",
  "B: exponentiated Gaussian 5th and 95th percentiles.",
  "These empirical-Bayes state intervals omit process-variance estimation uncertainty.",
  "Containment of arithmetic truth in one replicate is not empirical coverage.",
  sprintf("Maximum 40-vs-60-node endpoint difference: %.12g", max(intervals$quadrature_40_vs_60_max_difference)),
  "All baseline data, fit records and point-estimate files have unchanged hashes.",
  capture.output(print(summary_rows, row.names = FALSE)),
  "Native SE / exact conditional SE ranges by series:",
  capture.output(aggregate(native_to_conditional_se_ratio ~ series, states, range))),
  "output/interval_validation.txt")
print(summary_rows, row.names = FALSE)
cat("Maximum quadrature difference:", max(intervals$quadrature_40_vs_60_max_difference), "\n")
