# Scenario 4: regional recruitment growth

[Open the report](report.html) · [Browse all four scenarios](../index.html)

**Current evidence:** [30 paired realizations per operating pattern](../replicated_30/report.html) now compare A, B and C under all four truths, including covariance estimation under constant biomass. The local data, fitting scripts and figures retain the original illustration.
The updated report reads the repeated-study summaries for current conclusions. Commands below reproduce the original example; use the repeated-study instructions for the 30-realization experiment.


This scenario evaluates estimation of increasing total biomass. Western biomass remains constant while Central and Eastern biomass increase through reduced fishing mortality and greater recruitment biomass input. The original illustration uses one realization of annual observations from 1980 through 2026, with each region initially at relative biomass 1. Movement is zero throughout.

The central research objective is to identify estimation assumptions that remain dependable when the true regional pattern is unknown. The [robustness comparison](../robustness/report.html) evaluates this growth case alongside constant biomass, redistribution and depletion, using percentage errors on a common scale and tracking false regional trends separately.

## Assumptions and configuration

The editable settings are in [config.R](config.R). Before the 2000 survey, each region has fishing mortality and recruitment rate `F = r = log(2)/10` per year. These balanced rates maintain constant biomass. The changed rates apply in the 26 annual intervals after the 2000 survey through the 2026 survey, so 2001 is the first affected observation:

| Region | Fishing mortality F | Recruitment rate r | Net growth g = r − F | Biomass doubling time |
|---|---:|---:|---:|---:|
| Western | 0.069315 | 0.069315 | 0 | Constant biomass |
| Central | 0.051986 | 0.086643 | 0.034657 | 20 years |
| Eastern | 0.034657 | 0.103972 | 0.069315 | 10 years |

Recruitment rate is a stylized gross biomass addition per unit current biomass per year. Somatic growth and natural losses balance. The operating model follows `dB/dt = (r − F) B`; each year's integrated biomass is `J = B_previous * expm1(g)/g`, with `J = B_previous` at `g = 0`. Fishing catch is `F * J` and recruitment biomass is `r * J`. Their difference equals the annual biomass increase. These assumptions describe biomass accounting for an estimator comparison; an age-structured model would represent recruitment and survival in greater biological detail.

Half of each positive net growth rate comes from lower fishing mortality and half from greater recruitment input: relative to baseline `f0 = log(2)/10`, `F = f0 − g/2` and `r = f0 + g/2`. West retains its baseline balance. Biomass in 2026 is 1.000 Western, 2.462 Central, and 6.063 Eastern; total biomass rises from 3 to 9.525, an increase of 217.5%. Positive fishing mortality operates in every region before and after the change. Lower F can coincide with larger absolute catches as biomass increases.

For compatibility with the preceding scripts, configuration names `fishing_start` and `fishing_end` bound the changed-rate period, and the legacy truth column `fishing_exposure_years` equals `growth_exposure_years`. Rate columns ending in `_active` describe the annual interval ending in that row's survey year. The first row uses a balanced one-year prehistory. Recruitment, catch, and F columns are operating-model truth; the fitted models use the survey indices and supplied CVs.

All three estimation methods share the same observations. Regional CV is 0.30. Mean-unbiased lognormal sampling reuses baseline replicate 1's normal errors exactly, matched by year and region. Method A fits each region independently and sums the estimates; method B sums regional observations and fits the aggregate index; method C estimates the regional process covariance jointly. Method B receives the oracle annual CV calculated from known generating variances and true total biomass. Each fitted model retains the preceding scenarios' zero-drift random walk and log-centered observation convention.

Earlier numerical results, simulation data, and fitting code are preserved. The [prior-file manifest](provenance/prior_scenario_hashes.csv) records the earlier study files. Authorized editorial updates to reports, READMEs, the scenario index, and the study outline are handled separately from numerical preservation. Historical validation scripts and their results are refreshed to recognize those documented prose changes. The [native design record](provenance/native_scenario_design.md) documents input lineage and validation.

## Reproduction

Use the installed R packages recorded in [the session information](provenance/sessionInfo.txt), including rema 1.2.0 and RTMB 1.9. Run these commands in order from **this scenario directory**:

```sh
Rscript R/run_simulation.R
Rscript R/compute_intervals.R
Rscript R/verify_scenario.R
Rscript appendix_covariance/fit_example.R
Rscript appendix_covariance/validate_covariance.R
Rscript appendix_covariance/compute_joint_intervals.R
Rscript R/summarize_results.R
Rscript R/make_figures.R
quarto render report.qmd
```

The first command creates the observations and four native REMA fits. The covariance fit reads the saved observations. Remaining analysis and figure scripts read the saved fits; rendering reads the saved results. Validation checks exact biomass, recruitment and catch balances, paired observation errors, year-specific true totals, fitted Gaussian states, numerical flags, interval endpoints, covariance calculations, and preserved earlier numerical files.

The covariance fit uses six deterministic starting covariances and then a constrained Newton refinement over the full six-parameter covariance representation. The initial selected `nlminb` fit reported singular convergence; one Newton step reduced its maximum gradient to 1.08e−9. The original status and refinement trace are both retained. Independent covariance-space checks support the fitted rank-one boundary optimum. Conditional total intervals use regional-coordinate Gaussian quadrature, checked against a separate integration in the posterior covariance eigenbasis. This alternative avoids an unstable numerical check that conditions analytically on the nearly constant Western region.

The verification script checks this documented scenario-4 design, including rates and dates. For a different design, create an isolated scenario and update configuration, verification expectations, and report together.

## Results and figures

- [Total performance](output/total_performance.csv): annual errors and RMSE by evaluation period.
- [Regional performance](output/regional_performance.csv) and [overall regional performance](output/regional_overall_performance.csv): performance by region and period.
- [Endpoint changes](output/endpoint_changes.csv): estimated and true increases by region and for the total.
- [Figure 1: observations, regional estimates, and total biomass](output/figures/growth_estimation_comparison.png) ([PDF](output/figures/growth_estimation_comparison.pdf)).
- [Figure 2: biomass increase and estimation performance](output/figures/growth_performance.png) ([PDF](output/figures/growth_performance.pdf)).
- [Native fit diagnostics](output/fit_diagnostics.csv), [native verification](output/scenario_validation.txt), and [covariance verification](appendix_covariance/output/independent_validation.txt).
- [Native 90% intervals](output/replicate_01_intervals90.csv) and [joint covariance 90% intervals](appendix_covariance/output/joint_total_intervals90.csv).

Results describe this one realization. Conditional pointwise intervals hold fitted process parameters fixed. The repeated study now evaluates conditional-band coverage and paired estimation differences using 30 independent realizations per pattern. Regional covariance describes shared net biomass changes; separating fishing, recruitment, and movement as causal processes requires additional data and an explicit population model.
