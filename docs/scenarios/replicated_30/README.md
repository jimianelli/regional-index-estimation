# Thirty paired realizations per biological pattern

Open [report.html](report.html) for the full results, or the
[concise robustness comparison](../robustness/report.html). Editable report:
[report.qmd](report.qmd).

This experiment evaluates three estimators under four existing truths:
constant biomass, redistribution, regional fishing depletion, and regional
growth. There are 30 independent survey-error realizations, reused across
the four truths. Methods share observations within each realization.
The 120 scenario-realization combinations yield 360 method results:
480 native single-series REMA fits and 120 joint covariance fits.

## Main findings

- Mean total percentage RMSE, equally weighted across patterns, is
  **A 6.24%, B 4.96%, C 6.36%**.
- A and B have similar average accuracy under depletion and growth; their
  adverse-performance comparison remains unresolved at this simulation size.
- C improves regional RMSPE under all three changing patterns and total
  RMSPE under redistribution. It increases apparent endpoint changes in
  stable regions and has poor conditional coverage under redistribution.
- Mean final growth biomass is underestimated by about 13–15% with all methods.
- These comparisons retain REMA's log-centering convention and B's oracle
  aggregate CV. Matched centering is a priority before attributing the ranking
  solely to spatial assumptions.

## Reproduce

Run from this directory. Required versions used here are R 4.6.1,
rema 1.2.0, and RTMB 1.9. Plotting uses ggplot2; report rendering uses
Quarto and knitr. The parent study's original truth and illustration files
are required for provenance and regression checks.

~~~sh
Rscript R/run_all.R
quarto render report.qmd
python3 R/validate_report.py
~~~

The batch driver runs these stages in separate R processes:

1. Prepare and validate paired data.
2. Fit native regional and combined models.
3. Fit joint covariance models.
4. Integrate conditional biomass intervals.
5. Summarize performance, diagnostics and paired regional changes.
6. Independently validate numerical modules and performance summaries.
7. Produce three figures as PNG and PDF.

Fit and interval checkpoints carry hashes of their sources and inputs.
Unchanged inputs reuse completed checkpoints. A signature mismatch stops
the run; retain the current directory and use a separate output directory
for a changed experiment.

The generation seed is **20260918**, with Mersenne-Twister, Inversion and
Rejection RNG conventions. The first five baseline realizations reproduce
the earlier study exactly; 25 additional realizations extend that stream.
Truth equations and the first realization of every scenario were checked
against the prior files. The 5,000 whole-replicate bootstrap resamples use
seed **20260920**.

## What the scores mean

The primary score computes percentage RMSE over 47 years within each
realization and then averages the 30 scores. Monte Carlo SE is calculated
across independent realizations. Paired contrasts subtract methods within
each realization. Across-pattern averages give each of the four fixed
truths equal weight. Adverse performance is the largest scenario-specific
mean score. Bootstrap intervals resample whole replicate vectors so pairing
among methods and scenarios is preserved.

Endpoint scores use 2000–2010 for redistribution and 2000–2026 for the other
patterns. Regional percentage RMSE divides each annual error by its regional
truth. Endpoint-change errors divide by initial true regional biomass.
The stable-region 10% threshold is a descriptive tolerance. The baseline
checks three stable regions; each other pattern checks one.

Conditional 90% intervals retain state covariance while holding fitted
process parameters fixed. Coverage averages each realization's fraction
of years containing truth; its MCSE uses the 30 realization summaries.
This evaluates the conditional interval procedure. Process-parameter
uncertainty remains a separate extension.

## Outputs and diagnostics

- [Total summaries](output/total_summary.csv),
  [regional summaries](output/regional_summary.csv),
  [paired total contrasts](output/paired_differences.csv),
  [paired regional contrasts](output/paired_regional_differences.csv),
  [regional endpoint summaries](output/endpoint_summary.csv).
- [Average/adverse summaries](output/robustness_summary.csv),
  [paired robustness contrasts](output/robustness_paired.csv) and the saved
  [bootstrap draws](output/robustness_bootstrap.rds).
- [Annual total estimates](output/total_annual.csv),
  [annual regional estimates](output/regional_annual.csv) and
  [conditional interval calculations](output/total_intervals.csv).
- [Native diagnostics](output/native_diagnostics.csv),
  [joint diagnostics](output/covariance_diagnostics.csv) and all deterministic
  [joint starts](output/covariance_starts.csv).
- Checkpoints in output/fits contain data, selected parameters, states,
  state covariance, source/input signatures and diagnostics.

All 600 selected production fits passed numerical checks. Twelve native fits
required optimization of the same exact scalar Gaussian marginal likelihood;
all selected zero process variance. Three production covariance fits used an
alternative regional Cholesky ordering for conditioning. The stress test,
which deliberately used common starting SDs, needed four such order changes.
Original optimizer and Hessian flags are retained separately from final
numerical validity. Rank-deficient covariance estimates are permitted.

In native diagnostics, fields prefixed with initial describe the original
rema optimizer. The final process SD and exact-likelihood diagnostics describe
the selected result. The legacy log_process_sd field retains the original
native value; process_sd contains the selected value. Use the explicit
initial/final fields when comparing them.

Validation records include:

- [Rendered-document checks](output/report_validation.json): all seven HTML
  pages have valid local links, resolved cross-references and figure lightboxes;
  the new report embeds the current three figure files exactly.
- [Native regression checks](output/native_module_validation.csv): 12 saved
  fit comparisons, including conditional states and exact zero-variance limits.
- [Data generation checks](output/data_validation.txt).
- [Covariance validation](output/covariance_module_validation.csv):
  30 checks, including all 120 stress fits, independent Gaussian calculations,
  diagonal/native equivalence, zero-process limits and derivative checks.
- [Conditional interval validation](output/conditional_interval_validation.csv):
  21 checks against previous calculations and analytic or independent cases.
- [Summary validation](output/summary_validation.csv):
  22 checks, including all 5,000 bootstrap calculations.
- [Figure checks](output/figures/figure_validation.csv).
- [Preservation audit](provenance/prior_file_preservation.json):
  316 prior files checked; 297 unchanged and 19 authorized document changes.
  Previous numerical assets and model scripts remain unchanged.

The failed initial native pass is retained in
provenance/native_initial_pass for diagnostic traceability. Production
results use the subsequent fully checked batch. The statistical model and
the original core covariance implementation remain unchanged.

## Source map

The design is in [config.R](config.R) and [provenance/design.md](provenance/design.md).
The original covariance equations are in the
[movement report appendix](../west_to_east_50pct_2000_2010/report.html#sec-covariance-appendix).
The [core RTMB model](R/correlated_rema_rtmb.R) is a byte-identical copy.
[fit_native.R](R/fit_native.R), [fit_covariance.R](R/fit_covariance.R) and
[conditional_intervals.R](R/conditional_intervals.R) implement repeatable
fitting and conditional uncertainty calculations. The readable scoring
equations correspond to [summarize_results.R](R/summarize_results.R) and
[summarize_regional_comparisons.R](R/summarize_regional_comparisons.R).
