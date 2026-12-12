# Thirty independent survey-error realizations, paired across all four truths.
config <- list(
  title = "Robust regional-index estimation: 30 paired simulations per scenario",
  years = 1980:2026,
  areas = c("western", "central", "eastern"),
  n_replicates = 30L,
  observation_cv = 0.30,
  seed = 20260918L,
  expected_rema_version = "1.2.0",
  baseline_directory = "../..",
  interval_level = .90,
  mc_confidence = .95,
  initial_process_sd = .10,
  gradient_tolerance = 1e-4
)
scenarios <- data.frame(
  scenario_id = 1:4,
  scenario = c("baseline", "redistribution", "depletion", "growth"),
  label = c("Constant regional biomass", "West-to-east redistribution",
            "Regional fishing depletion", "Central and East growth"),
  directory = c(".", "scenarios/west_to_east_50pct_2000_2010",
    "scenarios/fishing_depletion_west_high_central_mid_east_zero",
    "scenarios/recruitment_growth_west_constant_central_east_increasing"),
  change_start = rep(2000L,4), change_end = c(2026L,2010L,2026L,2026L),
  stringsAsFactors = FALSE
)
