# Run from the west_to_east_50pct_2000_2010 scenario directory:
# Rscript appendix_covariance/fit_example.R
# Uses saved observations; creates only appendix_covariance/output files.
library(RTMB)
source("appendix_covariance/correlated_rema_rtmb.R")
destination <- "appendix_covariance/output"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
protected_paths <- c(list.files("data", full.names = TRUE),
  list.files("output", recursive = TRUE, full.names = TRUE),
  list.files("R", full.names = TRUE), "config.R")
protected_hashes <- tools::md5sum(protected_paths)
write.csv(data.frame(path = names(protected_hashes), md5 = unname(protected_hashes)),
          file.path(destination, "existing_scenario_hashes.csv"), row.names = FALSE)

observations <- read.csv("data/area_observations.csv")
areas <- c("western", "central", "eastern")
years <- sort(unique(observations$year))
stopifnot(identical(unique(observations$replicate), 1L), all(diff(years) == 1L),
          nrow(observations) == length(years) * length(areas))
index <- cv <- matrix(NA_real_, length(years), length(areas),
                      dimnames = list(years, areas))
for (aa in areas) {
  rows <- observations[observations$area == aa, ]
  stopifnot(!anyDuplicated(rows$year))
  index[, aa] <- rows$observation[match(years, rows$year)]
  cv[, aa] <- rows$rema_cv[match(years, rows$year)]
}
native <- lapply(areas, function(aa) readRDS(paste0("output/fits/rep01_", aa, ".rds")))
native_sd <- vapply(native, function(x) exp(unname(x$optimizer$par["log_PE"])), numeric(1))

# Four fixed starts explore the same likelihood, data and six parameters.
# Cholesky degeneracy can otherwise produce misleading stationary points.
start_Q <- list(isotropic = diag(0.10^2, 3), native_diagonal = diag(native_sd^2))
for (rho in c(-0.5, -0.9)) {
  candidate <- diag(0.10^2, 3)
  candidate[1, 3] <- candidate[3, 1] <- rho * 0.10^2
  start_Q[[paste0("west_east_", rho)]] <- candidate
}
obj <- make_correlated_rema(index, cv, start_Q[[1]])
lower <- c(rep(0, 3), rep(-Inf, 3))
fits <- lapply(start_Q, function(Q) {
  start <- unlist(parameters_from_Q(Q), use.names = FALSE)
  nlminb(start, obj$fn, obj$gr, lower = lower,
         control = list(iter.max = 2000, eval.max = 3000, rel.tol = 1e-11,
                        x.tol = 1e-10))
})
best <- which.min(vapply(fits, function(x) x$objective, numeric(1)))
opt <- fits[[best]]
parameters <- obj$env$parList(opt$par)
Q <- process_covariance(parameters)
dimnames(Q) <- list(areas, areas)
process_sd <- sqrt(diag(Q))
correlation <- Q / outer(process_sd, process_sd)
correlation[outer(process_sd, process_sd) < 1e-12] <- NA_real_
eigenvalues <- eigen(Q, symmetric = TRUE, only.values = TRUE)$values
gradient <- obj$gr(opt$par)
projected_gradient <- gradient
at_lower <- opt$par <= lower + 1e-8
projected_gradient[at_lower & gradient > 0] <- 0
hessian <- obj$he(opt$par)
hessian_eigenvalues <- eigen(hessian, symmetric = TRUE, only.values = TRUE)$values

filter <- regional_filter(log(index), log1p((cv + 1e-7)^2), Q)
smooth <- regional_smoother(filter)
colnames(smooth$mean) <- areas
totals <- do.call(rbind, lapply(seq_along(years), function(tt) {
  moments <- regional_total_moments(smooth$mean[tt, ], smooth$covariance[[tt]])
  data.frame(year = years[tt], estimate = moments$point,
    conditional_posterior_mean = moments$posterior_mean,
    conditional_posterior_sd = moments$posterior_sd,
    same_marginals_zero_covariance_sd = moments$diagonal_only_sd,
    off_diagonal_variance_contribution = moments$off_diagonal_variance,
    truth = 3, Q_estimation_uncertainty_included = FALSE)
}))
states <- do.call(rbind, lapply(seq_along(years), function(tt) {
  data.frame(year = years[tt], area = areas, log_mean = smooth$mean[tt, ],
             log_variance = diag(smooth$covariance[[tt]]),
             estimate = exp(smooth$mean[tt, ]))
}))
starts <- do.call(rbind, lapply(seq_along(fits), function(ii) {
  fit <- fits[[ii]]
  data.frame(start = names(fits)[ii], nll = fit$objective,
    convergence = fit$convergence, message = fit$message,
    max_abs_gradient = max(abs(obj$gr(fit$par))), selected = ii == best)
}))
diagnostics <- list(selected_start = names(fits)[best], nll = opt$objective,
  convergence = opt$convergence, message = opt$message,
  max_abs_gradient = max(abs(gradient)),
  max_abs_projected_gradient = max(abs(projected_gradient)),
  process_eigenvalues = eigenvalues, cholesky_diagonal = parameters$q_diag,
  hessian_eigenvalues = hessian_eigenvalues,
  hessian_positive_definite = all(hessian_eigenvalues > 0),
  numerical_process_rank = sum(eigenvalues > max(eigenvalues) * 1e-6),
  mean_relative_error_pct = mean(totals$estimate / totals$truth - 1) * 100,
  rmse = sqrt(mean((totals$estimate - totals$truth)^2)),
  RTMB_version = as.character(packageVersion("RTMB")))

# Diagonal-Q equivalence retains native REMA centering, initial prior and CV.
diagonal_filter <- regional_filter(log(index), log1p((cv + 1e-7)^2), diag(native_sd^2))
diagonal_smooth <- regional_smoother(diagonal_filter)
native_means <- do.call(cbind, lapply(native, function(x) x$estimates$log_estimate))
native_nll <- sum(vapply(native, function(x) x$optimizer$objective, numeric(1)))
diagnostics$diagonal_native_log_mean_max_error <- max(abs(diagonal_smooth$mean - native_means))
diagnostics$diagonal_native_nll_difference <- diagonal_filter$nll - native_nll
stopifnot(diagnostics$diagonal_native_log_mean_max_error < 1e-8,
          abs(diagnostics$diagonal_native_nll_difference) < 1e-6,
          abs(filter$nll - opt$objective) < 1e-8,
          identical(unname(protected_hashes), unname(tools::md5sum(protected_paths))))

saveRDS(list(years = years, areas = areas, index = index, cv = cv,
  native_process_sd = native_sd, parameters = parameters, optimizer = opt,
  all_optimizers = fits, starts = starts, Q = Q, process_sd = process_sd,
  correlation = correlation, smoothed = smooth, totals = totals, states = states,
  diagnostics = diagnostics, gradient = gradient, hessian = hessian),
  file.path(destination, "correlated_rema_fit.rds"))
write.csv(Q, file.path(destination, "process_covariance.csv"))
write.csv(correlation, file.path(destination, "process_correlation.csv"))
write.csv(totals, file.path(destination, "total_estimates.csv"), row.names = FALSE)
write.csv(states, file.path(destination, "regional_estimates.csv"), row.names = FALSE)
write.csv(starts, file.path(destination, "optimizer_starts.csv"), row.names = FALSE)
writeLines(capture.output(str(diagnostics)), file.path(destination, "fit_diagnostics.txt"))
writeLines(capture.output(sessionInfo()), file.path(destination, "session_info.txt"))
print(starts, row.names = FALSE)
print(Q)
print(correlation)
print(diagnostics)
print(tail(totals, 1), row.names = FALSE)
