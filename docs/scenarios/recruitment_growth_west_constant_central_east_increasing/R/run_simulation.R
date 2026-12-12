# Run from the study directory: Rscript R/run_simulation.R
# This uses the installed rema package without modifying its likelihood.
source("config.R")
stopifnot(config$n_replicates == 1L, length(config$years) == 47L,
          identical(config$areas, c("western", "central", "eastern")))
stopifnot(as.character(packageVersion("rema")) == config$expected_rema_version)
for (d in c("data", "output", "output/fits", "output/figures", "provenance")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
# Common random numbers: reuse original baseline replicate 1; draw no new noise.
baseline <- readRDS(file.path(config$baseline_directory, "data/simulation.rds"))
noise <- baseline$observations[baseline$observations$replicate == config$reuse_baseline_replicate, ]
stopifnot(config$fishing_end > config$fishing_start,
          identical(names(config$fishing_mortality), config$areas),
          config$fishing_mortality["western"] > config$fishing_mortality["central"],
          config$fishing_mortality["central"] > config$fishing_mortality["eastern"],
          config$fishing_mortality["eastern"] > 0,
          identical(names(config$recruitment_rate), config$areas),
          max(abs(config$recruitment_rate - config$fishing_mortality - config$net_growth_rate)) < 1e-14,
          config$net_growth_rate["western"] == 0, config$movement_rate == 0)
write_csv <- function(x, path) write.csv(x, path, row.names = FALSE, na = "")

truth <- expand.grid(year = config$years, area = config$areas,
                     replicate = seq_len(config$n_replicates),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
truth$species <- config$species
# Each row describes the annual interval ending at its survey. Rates change
# after the 2000 survey, first affecting the 2001 observation. The first row
# describes the same balanced prehistory as the remaining pre-2000 intervals.
# dB/dt = (r-F) B; other growth and natural losses balance, and movement is zero.
truth$growth_exposure_years <- pmax(0, pmin(truth$year, config$fishing_end) - config$fishing_start)
truth$fishing_exposure_years <- truth$growth_exposure_years # legacy changed-rate exposure name
truth$rates_changed <- truth$year > config$fishing_start & truth$year <= config$fishing_end
truth$fishing_mortality <- unname(config$fishing_mortality[truth$area])
truth$recruitment_rate <- unname(config$recruitment_rate[truth$area])
truth$net_growth_rate <- unname(config$net_growth_rate[truth$area])
truth$fishing_mortality_active <- ifelse(truth$rates_changed, truth$fishing_mortality,
  unname(config$baseline_fishing_mortality[truth$area]))
truth$recruitment_rate_active <- ifelse(truth$rates_changed, truth$recruitment_rate,
  unname(config$baseline_recruitment_rate[truth$area]))
truth$net_growth_rate_active <- truth$recruitment_rate_active - truth$fishing_mortality_active
truth$biomass <- config$biomass_per_area *
  exp(truth$net_growth_rate * truth$growth_exposure_years)
previous_exposure <- pmax(0, pmin(truth$year - 1L, config$fishing_end) - config$fishing_start)
truth$biomass_previous_year <- config$biomass_per_area *
  exp(truth$net_growth_rate * previous_exposure)
# Integrated biomass over the one-year interval: Bprev * (exp(g)-1)/g.
# The g=0 limit is Bprev. It supplies exact recruitment and fishing amounts.
truth$integrated_biomass <- truth$biomass_previous_year
changing <- truth$net_growth_rate_active != 0
truth$integrated_biomass[changing] <- truth$biomass_previous_year[changing] *
  expm1(truth$net_growth_rate_active[changing]) / truth$net_growth_rate_active[changing]
truth$fishing_catch <- truth$fishing_mortality_active * truth$integrated_biomass
truth$recruitment_biomass <- truth$recruitment_rate_active * truth$integrated_biomass
truth$net_production <- truth$recruitment_biomass - truth$fishing_catch
truth$other_net_production <- 0
truth$net_movement <- 0
truth$units <- "relative biomass"
observations <- truth
names(observations)[names(observations) == "biomass"] <- "true_biomass"
sigma <- sqrt(log1p(config$observation_cv^2))
noise_index <- match(paste(observations$year, observations$area), paste(noise$year, noise$area))
stopifnot(!anyNA(noise_index), !anyDuplicated(noise_index))
observations$normal_deviate <- noise$normal_deviate[noise_index]
observations$noise_source <- "baseline replicate 1; seed 20260918; year-area aligned"
observations$observation <- observations$true_biomass *
  exp(sigma * observations$normal_deviate - sigma^2 / 2)
observations$generating_variance <- (observations$true_biomass * config$observation_cv)^2
observations$generating_se <- sqrt(observations$generating_variance)
observations$rema_cv <- config$observation_cv
observations$rema_log_sd <- sigma
# An implied SE under the CV interface; not the known unconditional generating SE.
observations$rema_implied_reporting_se <- observations$observation * observations$rema_cv
combined <- aggregate(cbind(true_biomass, observation, generating_variance, fishing_catch, recruitment_biomass, net_production) ~
                        replicate + year, observations, sum)
combined$generating_se <- sqrt(combined$generating_variance)
# Oracle moment CV: variance is propagated on the arithmetic scale first.
combined$rema_cv <- combined$generating_se / combined$true_biomass
combined$rema_log_sd <- sqrt(log1p(combined$rema_cv^2))
combined$rema_implied_reporting_se <- combined$observation * combined$rema_cv
combined$units <- "relative biomass"
write_csv(truth, "data/truth.csv")
write_csv(observations, "data/area_observations.csv")
write_csv(combined, "data/combined_observations.csv")
saveRDS(list(config = config, RNGkind = baseline$RNGkind, noise_source = "reused baseline replicate 1", truth = truth,
             observations = observations, combined = combined), "data/simulation.rds")
stopifnot(nrow(observations) == 141L, nrow(combined) == 47L,
          all(diff(combined$true_biomass[combined$year >= config$fishing_start]) > 0),
          all(abs(combined$rema_cv - combined$generating_se / combined$true_biomass) < 1e-12))

extract_fit <- function(fit, id, rep_id, series, warnings) {
  at <- fit$opt$par
  # Explicitly evaluate at the optimizer's final parameter before extracting modes.
  fit$fn(at)
  gradient <- as.numeric(fit$gr(at))
  hessian <- stats::optimHess(at, fit$fn, fit$gr)
  fit$fn(at)
  report <- fit$report()
  log_b <- as.numeric(report$log_biomass_pred)
  # Read exactly the log-biomass ADREPORT convention used by tidy_rema().
  sdrep <- fit$sdrep
  sd_ok <- inherits(sdrep, "sdreport")
  se_log <- if (sd_ok) as.numeric(sdrep$sd[names(sdrep$value) == "log_biomass_pred"]) else rep(NA_real_, length(log_b))
  if (length(se_log) != length(log_b)) se_log <- rep(NA_real_, length(log_b))
  process_sd <- exp(unname(at["log_PE"]))
  ev <- eigen(hessian, symmetric = TRUE, only.values = TRUE)$values
  boundary <- process_sd < config$near_boundary_process_sd
  weak <- min(ev) < config$weak_log_pe_hessian
  numerical_ok <- fit$opt$convergence == 0 && all(is.finite(gradient)) &&
    max(abs(gradient)) < config$gradient_tolerance && all(is.finite(log_b))
  uncertainty_ok <- numerical_ok && sd_ok && isTRUE(sdrep$pdHess) &&
    all(is.finite(se_log)) && !boundary && !weak
  status <- if (!numerical_ok) "numerical concern" else if (boundary || weak) {
    "near-zero / weak process variance"
  } else if (!uncertainty_ok) "uncertainty concern" else "regular fit"
  diagnostics <- data.frame(fit_id = id, replicate = rep_id, series = series,
    convergence = fit$opt$convergence, optimizer_message = fit$opt$message,
    objective = fit$opt$objective, max_abs_gradient = max(abs(gradient)),
    hessian_min_eigenvalue = min(ev), sdreport_pdHess = if(sd_ok) sdrep$pdHess else FALSE,
    log_process_sd = unname(at["log_PE"]), process_sd = process_sd,
    process_variance = process_sd^2, near_boundary = boundary,
    weak_hessian = weak, numerical_ok = numerical_ok,
    uncertainty_regular = uncertainty_ok, status = status,
    warnings = paste(unique(warnings), collapse = " | "))
  estimates <- data.frame(fit_id = id, replicate = rep_id, series = series,
    year = config$years, log_estimate = log_b, estimate = exp(log_b),
    se_log = se_log, delta_se = exp(log_b) * se_log,
    raw_lci = exp(log_b - qnorm(.975) * se_log),
    raw_uci = exp(log_b + qnorm(.975) * se_log),
    uncertainty_regular = uncertainty_ok, status = status)
  # Diagnostic evaluations of the SAME REMA objective, not extra fitted scenarios.
  profile <- do.call(rbind, lapply(config$profile_process_sd, function(pe) {
    p <- at
    p["log_PE"] <- log(pe)
    val <- tryCatch(fit$fn(p), error = function(e) NA_real_)
    data.frame(fit_id = id, replicate = rep_id, series = series,
      process_sd = pe, objective = val, delta_nll_from_optimizer = val - fit$opt$objective)
  }))
  fit$fn(at)
  # Portable numeric records; no serialized live TMB external pointers.
  saveRDS(list(input = fit$input, optimizer = fit$opt, report = report,
    sdreport_summary = if(sd_ok) summary(sdrep) else NULL,
    pdHess = if(sd_ok) sdrep$pdHess else FALSE,
    fixed_covariance = if(sd_ok) sdrep$cov.fixed else NULL,
    gradient = gradient, hessian = hessian, diagnostics = diagnostics,
    estimates = estimates, profile = profile, warnings = warnings),
    file.path("output/fits", paste0(id, ".rds")))
  list(diagnostics = diagnostics, estimates = estimates, profile = profile)
}

results <- list()
for (r in seq_len(config$n_replicates)) {
  for (series in c(config$areas, "combined")) {
    id <- sprintf("rep%02d_%s", r, series)
    cat("\nFitting", id, "\n")
    d <- if (series == "combined") combined[combined$replicate == r, ] else {
      observations[observations$replicate == r & observations$area == series, ]
    }
    d <- d[order(d$year), ]
    dat <- data.frame(year = d$year, strata = series,
                      biomass = d$observation, cv = d$rema_cv)
    input <- rema::prepare_rema_input(model_name = id, biomass_dat = dat,
      multi_survey = FALSE, start_year = min(config$years), end_year = max(config$years),
      PE_options = list(initial_pars = log(config$initial_process_sd), penalty_options = "none"))
    warning_text <- character()
    fit <- withCallingHandlers(rema::fit_rema(input, n.newton = 0,
      do.sdrep = TRUE, do.check = FALSE, save.sdrep = TRUE),
      warning = function(w) {
        warning_text <<- c(warning_text, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    results[[id]] <- extract_fit(fit, id, r, series, warning_text)
  }
}
diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostics"))
estimates <- do.call(rbind, lapply(results, `[[`, "estimates"))
profiles <- do.call(rbind, lapply(results, `[[`, "profile"))
write_csv(diagnostics, "output/fit_diagnostics.csv")
write_csv(estimates, "output/fit_estimates.csv")
write_csv(profiles, "output/process_variance_profile.csv")

totals <- do.call(rbind, lapply(seq_len(config$n_replicates), function(r) {
  z <- estimates[estimates$replicate == r, ]
  regional <- z[z$series != "combined", ]
  a <- aggregate(cbind(estimate, variance = delta_se^2) ~ year, regional, sum,
                 na.action = na.pass)
  a$se_log <- sqrt(a$variance) / a$estimate
  a$method <- "A: fit areas, then sum"
  a$uncertainty_regular <- all(regional$uncertainty_regular)
  b <- z[z$series == "combined", c("year", "estimate", "se_log", "uncertainty_regular")]
  b$variance <- (b$estimate * b$se_log)^2
  b$method <- "B: sum surveys, then fit"
  out <- rbind(a, b[, names(a)])
  out$replicate <- r
  year_truth <- combined[combined$replicate == r, c("year", "true_biomass")]
  out$truth <- year_truth$true_biomass[match(out$year, year_truth$year)]
  stopifnot(!anyNA(out$truth))
  out$error <- out$estimate - out$truth
  out$relative_error_pct <- 100 * out$error / out$truth
  out$raw_lci <- exp(log(out$estimate) - qnorm(.975) * out$se_log)
  out$raw_uci <- exp(log(out$estimate) + qnorm(.975) * out$se_log)
  out
}))
metrics <- do.call(rbind, lapply(split(totals, list(totals$replicate, totals$method)), function(d) {
  terminal <- d[d$year == max(config$years), ]
  data.frame(replicate = d$replicate[1], method = d$method[1],
    mean_estimate = mean(d$estimate), mean_error = mean(d$error),
    mean_relative_error_pct = mean(d$relative_error_pct),
    rmse = sqrt(mean(d$error^2)), terminal_estimate = terminal$estimate,
    terminal_error_pct = terminal$relative_error_pct,
    uncertainty_regular = all(d$uncertainty_regular))
}))
write_csv(totals, "output/total_estimates.csv")
write_csv(metrics, "output/replicate_comparison.csv")
saveRDS(list(config = config, diagnostics = diagnostics, estimates = estimates,
             totals = totals, metrics = metrics, profiles = profiles), "output/results.rds")
writeLines(capture.output(sessionInfo()), "provenance/sessionInfo.txt")
writeLines(capture.output(packageDescription("rema")), "provenance/rema_package_description.txt")
for (n in c("prepare_rema_input", "fit_rema", "fit_tmb", "tidy_rema", "check_convergence", "set_defaults", "set_PE_options")) {
  writeLines(deparse(get(n, asNamespace("rema"))), file.path("provenance", paste0(n, ".R.txt")))
}
package_files <- file.path(find.package("rema"), c("DESCRIPTION", "libs/rema.so", "R/rema.rdb"))
write_csv(data.frame(file = package_files, md5 = unname(tools::md5sum(package_files))), "provenance/installed_package_hashes.csv")
stopifnot(nrow(diagnostics) == 4L, nrow(estimates) == 188L, nrow(totals) == 94L,
          nrow(metrics) == 2L, sum(diagnostics$series == "combined") == 1L)
cat("\nCompleted exactly 1 regional recruitment-growth realization and 4 requested REMA fits.\n")
print(diagnostics[, c("fit_id", "process_sd", "max_abs_gradient", "sdreport_pdHess", "status")], row.names = FALSE)
print(metrics, row.names = FALSE)
