# Scenario 3: fishing-induced depletion with zero movement.
# Fishing applies between annual surveys after 2000 through 2026.
# Recruitment, growth and natural losses balance exactly in this stylized case.
config <- list(
  scenario_id = 3L,
  title = "Scenario 3: regional fishing depletion",
  species = "Alaska pollock",
  years = 1980:2026,
  areas = c("western", "central", "eastern"),
  n_replicates = 1L,
  biomass_per_area = 1,
  observation_cv = 0.30,
  seed = 20260918L,
  plot_replicate = 1L,
  expected_rema_version = "1.2.0",
  baseline_directory = "../..",
  reuse_baseline_replicate = 1L,
  fishing_start = 2000L,
  fishing_end = 2026L,
  fishing_mortality = c(western = log(2) / 10, central = log(2) / 20, eastern = 0),
  movement_rate = 0,
  initial_process_sd = 0.10,
  gradient_tolerance = 1e-4,
  near_boundary_process_sd = 1e-4,
  weak_log_pe_hessian = 1e-6,
  profile_process_sd = c(1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.10, 0.30)
)
