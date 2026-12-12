# Scenario 4: constant West and increasing Central/East biomass with zero movement.
# Regional rates change after the 2000 survey through 2026. Before the change,
# fishing and recruitment biomass additions balance at log(2)/10 per year.
# Somatic growth and natural losses balance throughout; recruitment is a
# stylized biomass addition per unit current biomass, rather than an age model.
base_rate <- log(2) / 10
net_growth <- c(western = 0, central = log(2) / 20, eastern = log(2) / 10)
config <- list(
  scenario_id = 4L,
  title = "Scenario 4: regional recruitment growth",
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
  # Compatibility names: these bound the changed-rate interval, while fishing
  # and recruitment also occur before 2000 at the balanced baseline rate.
  fishing_start = 2000L,
  fishing_end = 2026L,
  baseline_fishing_mortality = setNames(rep(base_rate, 3), names(net_growth)),
  baseline_recruitment_rate = setNames(rep(base_rate, 3), names(net_growth)),
  fishing_mortality = base_rate - net_growth / 2,
  recruitment_rate = base_rate + net_growth / 2,
  net_growth_rate = net_growth,
  movement_rate = 0,
  initial_process_sd = 0.10,
  gradient_tolerance = 1e-4,
  near_boundary_process_sd = 1e-4,
  weak_log_pe_hessian = 1e-6,
  profile_process_sd = c(1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.10, 0.30)
)
