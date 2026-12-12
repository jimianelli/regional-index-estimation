# Native REMA fits used by methods A (regional) and B (summed survey).
# Sourcing defines functions only. All returned records are portable: live TMB
# objects and external pointers stay inside fit_native_batch().

native_conditional_state <- function(y, observation_variance, process_sd,
                                     initial_mean = 10, initial_variance = 1e6) {
  n <- length(y)
  stopifnot(length(observation_variance) == n, n >= 2L,
            all(is.finite(y)), all(is.finite(observation_variance)),
            all(observation_variance > 0), is.finite(process_sd), process_sd >= 0)
  predicted_mean <- predicted_variance <- filtered_mean <- filtered_variance <- numeric(n)
  for (t in seq_len(n)) {
    predicted_mean[t] <- if (t == 1L) initial_mean else filtered_mean[t - 1L]
    predicted_variance[t] <- if (t == 1L) initial_variance else
      filtered_variance[t - 1L] + process_sd^2
    gain <- predicted_variance[t] / (predicted_variance[t] + observation_variance[t])
    filtered_mean[t] <- predicted_mean[t] + gain * (y[t] - predicted_mean[t])
    # The product form avoids subtracting nearly equal variances.
    filtered_variance[t] <- observation_variance[t] * predicted_variance[t] /
      (predicted_variance[t] + observation_variance[t])
  }
  mean <- filtered_mean
  variance <- filtered_variance
  for (t in rev(seq_len(n - 1L))) {
    gain <- filtered_variance[t] / predicted_variance[t + 1L]
    mean[t] <- filtered_mean[t] + gain * (mean[t + 1L] - predicted_mean[t + 1L])
    variance[t] <- filtered_variance[t] + gain^2 *
      (variance[t + 1L] - predicted_variance[t + 1L])
  }
  stopifnot(all(is.finite(variance)), all(variance > 0))
  list(mean = mean, variance = variance)
}

# Exact Gaussian marginal likelihood and analytic derivative in process variance.
# This is the same likelihood integrated by native REMA's Laplace calculation.
# Its zero-process limit remains well defined when exp(log_PE) approaches zero.
native_exact_marginal <- function(y, observation_variance, process_variance) {
  mean <- 10; variance <- 1e6; dmean <- dvariance <- nll <- score <- 0
  for (t in seq_along(y)) {
    if (t > 1L) {
      variance <- variance + process_variance
      dvariance <- dvariance + 1
    }
    innovation <- y[t] - mean
    total_variance <- variance + observation_variance[t]
    nll <- nll + .5 * (log(2 * pi) + log(total_variance) +
                       innovation^2 / total_variance)
    score <- score + .5 * (dvariance / total_variance -
      2 * innovation * dmean / total_variance -
      innovation^2 * dvariance / total_variance^2)
    gain <- variance / total_variance
    dgain <- dvariance * observation_variance[t] / total_variance^2
    mean <- mean + gain * innovation
    dmean <- (1 - gain) * dmean + dgain * innovation
    variance <- observation_variance[t] * variance / total_variance
    dvariance <- observation_variance[t]^2 * dvariance / total_variance^2
  }
  c(nll = unname(nll), score = unname(score))
}

native_exact_variance_fit <- function(y, observation_variance, initial_variance) {
  objective <- function(q) native_exact_marginal(y, observation_variance, q)[["nll"]]
  score <- function(q) native_exact_marginal(y, observation_variance, q)[["score"]]
  upper <- max(.01, stats::var(diff(y)),
    if (is.finite(initial_variance)) initial_variance else 0)
  zero <- objective(0)
  for (step in seq_len(20L)) {
    if (score(upper) > 0 && objective(upper) > zero) break
    upper <- upper * 10
  }
  stopifnot(is.finite(upper), score(upper) > 0)
  grid <- unique(c(0, 10^seq(-14, log10(upper), length.out = 121L)))
  values <- vapply(grid, objective, numeric(1))
  scores <- vapply(grid, score, numeric(1))
  candidates <- c(0, initial_variance)
  candidates <- candidates[is.finite(candidates) & candidates >= 0]
  crossings <- which(head(scores, -1L) < 0 & tail(scores, -1L) >= 0)
  for (j in crossings) {
    optimum <- uniroot(score, c(grid[j], grid[j + 1L]), tol = 1e-13)$root
    candidates <- c(candidates, optimum)
  }
  # Bounded objective minimizations also guard against a shallow minimum that
  # lands between sampled score crossings or a nearly flat boundary region.
  minima <- which(values[-c(1L, length(values))] <= head(values, -2L) &
                    values[-c(1L, length(values))] <= tail(values, -2L)) + 1L
  for (j in minima) candidates <- c(candidates, optimize(objective,
    c(grid[j - 1L], grid[j + 1L]), tol = 1e-12)$minimum)
  candidate_nll <- vapply(candidates, objective, numeric(1))
  best <- which.min(candidate_nll)
  # Prefer the exact zero limit when the objective differs only by roundoff.
  if (zero <= candidate_nll[best] + 1e-10) best <- 1L
  q <- candidates[best]
  qscore <- score(q)
  log_sd_score <- if (q > 0) 2 * q * qscore else 0
  valid <- is.finite(candidate_nll[best]) &&
    if (q == 0) qscore >= -1e-4 else abs(log_sd_score) < 1e-4
  list(process_variance = q, process_sd = sqrt(q), objective = candidate_nll[best],
    variance_score = qscore, log_sd_score = log_sd_score,
    numerical_valid = valid, upper_bound = upper,
    candidates = data.frame(process_variance = candidates, nll = candidate_nll))
}

fit_native_batch <- function(index, cv, combined_cv, years = 1980:2026,
                             areas = c("western", "central", "eastern"), id = "") {
  stopifnot(as.character(utils::packageVersion("rema")) == "1.2.0")
  index <- as.matrix(index)
  cv <- as.matrix(cv)
  n <- length(years)
  stopifnot(identical(dim(index), c(n, length(areas))),
            identical(dim(cv), dim(index)), length(combined_cv) == n,
            all(is.finite(index)), all(index > 0),
            all(is.finite(cv)), all(cv > 0),
            all(is.finite(combined_cv)), all(combined_cv > 0),
            all(diff(years) == 1L))
  records <- setNames(vector("list", length(areas) + 1L), c(areas, "combined"))
  regional_mean <- regional_variance <- matrix(NA_real_, n, length(areas),
                                               dimnames = list(years, areas))
  combined_mean <- combined_variance <- rep(NA_real_, n)

  for (series in names(records)) {
    series_id <- paste0(if (nzchar(id)) paste0(id, "_") else "", series)
    j <- match(series, areas)
    biomass <- if (series == "combined") rowSums(index) else index[, j]
    series_cv <- if (series == "combined") combined_cv else cv[, j]
    warnings <- character()
    input <- rema::prepare_rema_input(model_name = series_id,
      biomass_dat = data.frame(year = years, strata = series,
        biomass = biomass, cv = series_cv), multi_survey = FALSE,
      start_year = min(years), end_year = max(years),
      PE_options = list(initial_pars = log(0.10), penalty_options = "none"))
    fitted <- tryCatch(withCallingHandlers(
      rema::fit_rema(input, n.newton = 0, do.sdrep = TRUE,
                    do.check = FALSE, save.sdrep = TRUE),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)

    if (inherits(fitted, "error")) {
      observation_variance <- log1p((series_cv + exp(input$par$log_tau_biomass))^2)
      rescue <- native_exact_variance_fit(log(biomass), observation_variance, .01)
      stopifnot(isTRUE(rescue$numerical_valid))
      conditional <- native_conditional_state(log(biomass), observation_variance,
                                               rescue$process_sd)
      diagnostics <- data.frame(series = series, fit_id = series_id,
        convergence = NA_integer_, optimizer_message = conditionMessage(fitted),
        objective = NA_real_, maxgradient = NA_real_, max_abs_gradient = NA_real_,
        pdHess = FALSE, sdreport_pdHess = FALSE, process_sd = rescue$process_sd,
        log_process_sd = NA_real_, process_variance = rescue$process_variance,
        near_boundary = NA, weak_hessian = NA, hessian_min_eigenvalue = NA_real_,
        finite = TRUE, numerical_ok = FALSE, uncertainty_regular = FALSE,
        conditional_state_max_error = 0, conditional_variance_valid = TRUE,
        status = "native fit error; exact Gaussian rescue", rescue_used = TRUE,
        method_numerical_valid = TRUE, initial_process_sd = NA_real_,
        initial_convergence = NA_integer_, initial_maxgradient = NA_real_,
        initial_pdHess = FALSE, initial_conditional_state_max_error = NA_real_,
        initial_exact_objective = NA_real_, initial_native_exact_nll_error = NA_real_,
        final_exact_objective = rescue$objective, final_process_sd = rescue$process_sd,
        final_near_boundary = rescue$process_sd < 1e-4,
        final_variance_score = rescue$variance_score,
        final_log_sd_score = rescue$log_sd_score,
        warnings = paste(unique(warnings), collapse = " | "))
      records[[series]] <- list(input = input, optimizer = NULL, report = NULL,
        gradient = NULL, hessian = NULL, diagnostics = diagnostics,
        warnings = warnings, error = conditionMessage(fitted),
        log_mean = conditional$mean, point = exp(conditional$mean),
        conditional_variance = conditional$variance,
        initial_log_mean = NULL, initial_process_sd = NA_real_, rescue = rescue)
      if (series == "combined") {
        combined_mean <- conditional$mean
        combined_variance <- conditional$variance
      } else {
        regional_mean[, j] <- conditional$mean
        regional_variance[, j] <- conditional$variance
      }
      next
    }

    at <- fitted$opt$par
    fitted$fn(at)
    gradient <- as.numeric(fitted$gr(at))
    hessian <- tryCatch(stats::optimHess(at, fitted$fn, fitted$gr),
      error = function(e) matrix(NA_real_, length(at), length(at)))
    fitted$fn(at)
    report <- fitted$report()
    log_mean <- as.numeric(report$log_biomass_pred)
    process_sd <- exp(unname(at["log_PE"]))
    sd_ok <- inherits(fitted$sdrep, "sdreport")
    pd_hessian <- sd_ok && isTRUE(fitted$sdrep$pdHess)
    sd_summary <- if (sd_ok) withCallingHandlers(summary(fitted$sdrep),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }) else NULL
    se_log <- if (sd_ok) as.numeric(fitted$sdrep$sd[
      names(fitted$sdrep$value) == "log_biomass_pred"]) else rep(NA_real_, n)
    if (length(se_log) != n) se_log <- rep(NA_real_, n)
    eigenvalues <- if (all(is.finite(hessian)))
      eigen(hessian, symmetric = TRUE, only.values = TRUE)$values else NA_real_
    minimum_eigenvalue <- min(eigenvalues)
    near_boundary <- is.finite(process_sd) && process_sd < 1e-4
    weak_hessian <- is.finite(minimum_eigenvalue) && minimum_eigenvalue < 1e-6
    finite <- length(log_mean) == n && all(is.finite(log_mean)) &&
      is.finite(fitted$opt$objective) && is.finite(process_sd)
    maxgradient <- if (all(is.finite(gradient))) max(abs(gradient)) else Inf
    numerical_ok <- isTRUE(fitted$opt$convergence == 0L) && finite && maxgradient < 1e-4
    uncertainty_regular <- numerical_ok && pd_hessian && all(is.finite(se_log)) &&
      !near_boundary && !weak_hessian

    # Retain REMA's log-centered likelihood, initial N(10, 1e6) prior, and
    # fixed extra-CV term. The smoother conditions on the fitted process SD;
    # sdreport's estimated-process-parameter uncertainty is recorded separately.
    observation_variance <- log1p((series_cv + exp(input$par$log_tau_biomass))^2)
    conditional <- if (finite) native_conditional_state(log(biomass),
      observation_variance, process_sd) else
      list(mean = rep(NA_real_, n), variance = rep(NA_real_, n))
    state_error <- if (finite) max(abs(conditional$mean - log_mean)) else NA_real_
    initial_log_mean <- log_mean
    initial_process_sd <- process_sd
    initial_exact <- if (finite) native_exact_marginal(log(biomass),
      observation_variance, process_sd^2) else c(nll = NA_real_, score = NA_real_)
    initial_nll_error <- abs(initial_exact[["nll"]] - fitted$opt$objective)
    rescue_used <- finite && (maxgradient >= 1e-4 || state_error >= 1e-8 ||
                               initial_nll_error >= 1e-6)
    rescue <- NULL
    if (rescue_used) {
      rescue <- native_exact_variance_fit(log(biomass), observation_variance,
                                          process_sd^2)
      stopifnot(isTRUE(rescue$numerical_valid),
                rescue$objective <= initial_exact[["nll"]] + 1e-8)
      process_sd <- rescue$process_sd
      conditional <- native_conditional_state(log(biomass), observation_variance,
                                               process_sd)
      log_mean <- conditional$mean
    }
    final_state_error <- if (finite) max(abs(conditional$mean - log_mean)) else NA_real_
    conditional_valid <- finite && all(is.finite(conditional$variance)) &&
      all(conditional$variance > 0) && is.finite(final_state_error) && final_state_error < 1e-8
    if (finite && !conditional_valid)
      stop("Native versus exact conditional state discrepancy for ", series_id,
           ": ", format(final_state_error, digits = 12))
    method_numerical_valid <- conditional_valid && if (rescue_used)
      rescue$numerical_valid else maxgradient < 1e-4 && initial_nll_error < 1e-6

    status <- if (!numerical_ok) "numerical concern" else if (near_boundary || weak_hessian)
      "near-zero / weak process variance" else if (!uncertainty_regular)
      "uncertainty concern" else "regular fit"
    diagnostics <- data.frame(series = series, fit_id = series_id,
      convergence = fitted$opt$convergence, optimizer_message = fitted$opt$message,
      objective = fitted$opt$objective, maxgradient = maxgradient,
      max_abs_gradient = maxgradient, pdHess = pd_hessian, sdreport_pdHess = pd_hessian,
      process_sd = process_sd, log_process_sd = unname(at["log_PE"]),
      process_variance = process_sd^2, near_boundary = near_boundary,
      weak_hessian = weak_hessian, hessian_min_eigenvalue = minimum_eigenvalue,
      finite = finite, numerical_ok = numerical_ok,
      uncertainty_regular = uncertainty_regular && !rescue_used,
      conditional_state_max_error = final_state_error,
      conditional_variance_valid = conditional_valid, status = status,
      rescue_used = rescue_used, method_numerical_valid = method_numerical_valid,
      initial_process_sd = initial_process_sd,
      initial_convergence = fitted$opt$convergence,
      initial_maxgradient = maxgradient, initial_pdHess = pd_hessian,
      initial_conditional_state_max_error = state_error,
      initial_exact_objective = initial_exact[["nll"]],
      initial_native_exact_nll_error = initial_nll_error,
      final_exact_objective = if (rescue_used) rescue$objective else initial_exact[["nll"]],
      final_process_sd = process_sd,
      final_near_boundary = process_sd < 1e-4,
      final_variance_score = if (rescue_used) rescue$variance_score else initial_exact[["score"]],
      final_log_sd_score = if (rescue_used) rescue$log_sd_score else
        2 * process_sd^2 * initial_exact[["score"]],
      warnings = paste(unique(warnings), collapse = " | "))
    records[[series]] <- list(input = input, optimizer = fitted$opt, report = report,
      gradient = gradient, hessian = hessian, diagnostics = diagnostics,
      sdreport_summary = sd_summary,
      pdHess = pd_hessian,
      fixed_covariance = if (sd_ok) fitted$sdrep$cov.fixed else NULL,
      log_mean = log_mean, point = exp(log_mean), native_se_log = se_log,
      conditional_variance = conditional$variance, warnings = warnings,
      initial_log_mean = initial_log_mean, initial_process_sd = initial_process_sd,
      rescue = rescue)
    if (series == "combined") {
      combined_mean <- log_mean
      combined_variance <- conditional$variance
    } else {
      regional_mean[, j] <- log_mean
      regional_variance[, j] <- conditional$variance
    }
  }
  diagnostics <- do.call(rbind, lapply(records, `[[`, "diagnostics"))
  rownames(diagnostics) <- NULL
  regional_covariance <- lapply(seq_len(n), function(t) {
    value <- diag(regional_variance[t, ], nrow = length(areas))
    dimnames(value) <- list(areas, areas)
    value
  })
  list(regional = list(mean = regional_mean, point = exp(regional_mean),
                      covariance = regional_covariance),
       combined = list(mean = combined_mean, point = exp(combined_mean),
                       variance = combined_variance),
       process_sd = setNames(diagnostics$process_sd[match(areas, diagnostics$series)], areas),
       diagnostics = diagnostics, records = records)
}
