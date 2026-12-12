# Editable settings for ONE west-to-east redistribution realization.
config <- list(
  title = "Testing assumptions for region-specific indices",
  species = "Alaska pollock",
  years = 1980:2026,
  areas = c("western", "central", "eastern"),
  n_replicates = 1L,
  biomass_per_area = 1, # Relative biomass units; change scale here.
  observation_cv = 0.30,
  seed = 20260918L,
  plot_replicate = 1L, # Selected before generating/fitting, not by appearance.
  expected_rema_version = "1.2.0",
  baseline_directory = "../..",
  reuse_baseline_replicate = 1L,
  movement_start = 2000L, # Stated working assumption.
  movement_end = 2010L,
  donor_area = "western",
  receiver_area = "eastern",
  transfer_fraction_initial_donor = 0.50,
  initial_process_sd = 0.10,
  gradient_tolerance = 1e-4,
  near_boundary_process_sd = 1e-4,
  weak_log_pe_hessian = 1e-6,
  profile_process_sd = c(1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.10, 0.30)
)
