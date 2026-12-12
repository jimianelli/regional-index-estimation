# Scenario 3: regional fishing depletion

[Open the report](report.html) · [Estimation robustness](../robustness/report.html) · [Browse all four scenarios](../index.html) · [Regional-growth counterpart](../recruitment_growth_west_constant_central_east_increasing/report.html)

**Current evidence:** [30 paired realizations per operating pattern](../replicated_30/report.html) now compare A, B and C under all four truths, including covariance estimation under constant biomass. The local data, fitting scripts and figures retain the original illustration.
The updated report reads the repeated-study summaries for current conclusions. Commands below reproduce the original example; use the repeated-study instructions for the 30-realization experiment.


The research seeks estimation assumptions that remain reliable when the true regional biomass pattern is unknown. This scenario evaluates estimation of a declining biomass total when fishing causes regional depletion. The original illustration uses one realization of annual observations from 1980 through 2026. Western fishing mortality is highest, central mortality is intermediate, and eastern fishing mortality is zero. Each region begins at relative biomass 1. This declining-total case complements the constant-biomass baseline, conserved-total redistribution, and scenario 4's increasing total under reduced fishing and increased recruitment. In scenario 4, Western biomass remains constant while Central and Eastern biomass increase. Each case prescribes its biological mechanism so that estimated regional and total changes can be checked against known truth.

## Assumptions and configuration

The editable settings are in [config.R](config.R). Fishing acts in the 26 annual intervals after the 2000 survey through the 2026 survey. The configured instantaneous rates are:

| Region | Annual fishing mortality F | Fishing-only biomass half-life |
|---|---:|---:|
| Western | log(2)/10 = 0.069315 | 10 years |
| Central | log(2)/20 = 0.034657 | 20 years |
| Eastern | 0 | Constant biomass |

Net movement is zero. Recruitment, growth, and natural losses balance exactly, so net change from processes other than fishing is zero. Biomass follows `B_current = B_previous * exp(-F)` during each active interval; catch equals `B_previous - B_current`. These are stylized operating-model assumptions for comparing estimators. Catch and F are stored as truth columns; the fitted models use the survey indices and supplied CVs.

All three fitting methods share the same simulated observations. Regional sampling CV is 0.30, and the mean-unbiased lognormal observations reuse baseline replicate 1's normal errors exactly, matched by year and region. Method A fits each region independently and sums the estimates; method B sums the regional observations and fits the aggregate index; method C estimates a joint covariance matrix for the regional process. Method B's annual CV uses the known generating variances and true annual total for this controlled comparison.

The original numerical inputs, fitted results and figures for the five baseline realizations and preceding movement scenario are preserved. [The prior-file manifest](provenance/prior_scenario_hashes.csv) records 140 files at scenario 3 creation, including their earlier document versions. Authorized text revisions now frame all four scenarios. Current validation retains the original manifest, explicitly allows the named document and validator revisions, and continues to protect numerical inputs, fitted results, model code and figures. The refreshed native and covariance checks pass using the saved fits. The new scenario's [native design record](provenance/native_scenario_design.md) describes input lineage and uncertainty calculations.

## Reproduction

Use the installed R packages recorded in [the session information](provenance/sessionInfo.txt), including rema 1.2.0 and RTMB. Run these commands in the order shown from **this scenario directory**:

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

The first command creates the scenario observations and four native REMA fits. The covariance fit uses those saved observations. The remaining analysis and figure scripts read the saved fits; rendering reads the saved results. Validation covers fishing and catch balance, common observation errors, annual true totals, fitted Gaussian states, interval endpoints, covariance calculations, and preserved prior files.

The verification script checks the documented scenario-3 design, including the chosen F values and dates. When developing a different design, create an isolated scenario and update its configuration, verification expectations, and report together.

## Results and figures

- [Total performance](output/total_performance.csv): annual errors and RMSE summarized by evaluation period.
- [Regional performance](output/regional_performance.csv) and [overall regional performance](output/regional_overall_performance.csv): estimation performance by region and period.
- [Endpoint changes](output/endpoint_changes.csv): estimated and true depletion in each region and the total.
- [Figure 1: observations, regional estimates, and total biomass](output/figures/depletion_estimation_comparison.png) ([PDF](output/figures/depletion_estimation_comparison.pdf)).
- [Figure 2: depletion and estimation performance](output/figures/depletion_performance.png) ([PDF](output/figures/depletion_performance.pdf)).
- [Native fit diagnostics](output/fit_diagnostics.csv), [native verification](output/scenario_validation.txt), and [covariance verification](appendix_covariance/output/independent_validation.txt).
- [Native 90% intervals](output/replicate_01_intervals90.csv) and [joint-covariance 90% intervals](appendix_covariance/output/joint_total_intervals90.csv).

The fitted covariance represents shared net regional changes. Attributing them to fishing, recruitment or movement requires explicit process information; the known operating hypotheses supply that information in these controlled examples. Results describe this one realization. Conditional pointwise intervals hold fitted process parameters fixed. The [cross-scenario robustness comparison](../robustness/report.html) uses 30 paired realizations per pattern to assess conditional interval coverage and the consistency of differences between methods. Change severity, survey CV and mixed biological patterns remain priorities for extending these results.
