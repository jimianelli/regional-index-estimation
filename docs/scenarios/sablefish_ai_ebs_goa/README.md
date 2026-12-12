# Sablefish: staggered regional surveys

Results appear in the [management report](../../management_report/report.html#sec-sablefish).
This example adds 30 paired simulations using fixed domestic-longline survey
predictions from the three-region spatial model in Cheng and Goethel (2026).
The quantities are relative population numbers (RPN), in thousands: their sums
and proportions describe the survey index, rather than biomass or BRDs.

## Source and design

- [Spatial source and provenance](data/source_spatial/README.md), model `26.3a_Spat_3Reg`.
- [FAA source manifest](data/source_faa/source_manifest.json) and companion appendix
  provide context for the survey calendar and aggregation; their differing AI
  footprint is kept separate from the generating values.
- Public model repository pinned at `53b7a353fcb618a87e2a31cba93e2ff64e5fab5c`.
- [Exact source table](data/source_sablefish.csv), [survey calendar](data/survey_calendar.csv),
  [simulated observations](data/simulated_observations.csv), and
  [carry-forward inputs](data/carry_forward_inputs.csv).
- Annual fitting grid 1996–2025. Performance scored from 1997, after every region's
  first observation; recent period 2015–2025 and terminal year 2025 shown separately.
- AI has 14 observations in even years, 1996–2022; EBS has 14 in odd years,
  1997–2023; GOA has 29, annually through 2023 and again in 2025. All regions
  lack observations in 2024. Source BS is displayed as EBS, consistent with
  NOAA's description of the domestic longline survey on the eastern Bering Sea slope.
- Seed 20260922. Thirty histories, 57 observed cells per history, 1,710 observations.
  Source predictions in missing years serve as fixed test values, never observations.
- Errors are independent by region and year, arithmetic-mean-unbiased lognormal.
  Raw design log SD is converted as `CV = sqrt(exp(logSD^2)-1)`.
  The source assessment used 1.5 times raw log SD when fitting its population model.

## Estimators and interpretation

A fits separate annual log random walks with native REMA 1.2.0. C estimates a
full positive-semidefinite regional process covariance with the existing RTMB
extension. Both leave missing region-year cells missing and account for annual
elapsed time. Historical smoothed estimates use observations from the entire
record, including later years. Terminal regional gaps are conditional on the
available GOA observations through 2025.

B carries each region's latest simulated observation forward and fits scalar
REMA to their sum. The first total occurs in 1997. At least one fresh regional
observation is required each input year; 2024 remains missing. Assigned CVs use
the generating means and original CVs at the actual survey dates. This gives B
known sampling precision for the carried sum; the sum's target can differ from
the current-year regional total. Reused observations create serial error
dependence that scalar B ignores. Therefore B supplies point comparisons only.
It is a uniform carry-forward benchmark, distinct from historical operational
GOA-growth extrapolation or a complete FAA stock assessment.

All methods retain the earlier study's log-centered observation likelihood,
extra CV 1e-7, diffuse initial log mean 10 and variance 1e6. Point estimates
are exponentiated smoothed log states, summed across regions for A and C.
Simulation and fitting centering differ; a matching-centering comparison remains
a priority. The positive relationships learned by C are statistical associations;
the simplified index model estimates neither movement rates nor their causes.

## Results

Mean historical total-index RMSPE is 6.80% for A, 7.87% for B and 9.59% for C.
The paired C−A difference is 2.79 percentage points (95% Monte Carlo interval
2.20–3.38). AI and EBS reference indices decline after their last surveys, while
GOA rises; the linked model transfers that increase into the unsurveyed regions.
Mean 2025 total absolute errors are 25.65%, 25.90% and 40.30%, respectively.

Conditional 90% intervals are computed for A and C only, holding process
parameters fixed. Historical coverage is 95.75% and 89.08%; terminal coverage
is 18/30 and 1/30 histories. There are 1,800 annual intervals, of which 1,740
fall within the primary scoring window. Twenty-nine linked fits have process
rank two and one has rank three. All selected fits pass the numerical checks.
These results are conditional on one exploratory model trajectory and one
survey design. They remain separate from the original four-pattern average.

## Reproduce

Run from this directory, with R, REMA 1.2.0, RTMB and ggplot2 installed:

```sh
Rscript R/prepare_data.R
Rscript R/validate_native_module.R
Rscript R/run_native.R
Rscript R/run_covariance.R
Rscript R/run_intervals.R
Rscript R/summarize_results.R
Rscript R/make_figures.R
```

Source extraction is reproducible with `Rscript extract_source.R` from
`data/source_spatial`. The simulation scripts reuse the existing Longnose
covariance routines and replicated-study interval integration without changes.
Checkpoints record input and module hashes. Changed inputs require separate
output paths or explicitly removing stale checkpoints before refitting.

Saved outputs include component and joint diagnostics, optimizer starts, all
fitted states, interval calculations, per-history scores, Monte Carlo summaries,
and paired comparisons. The example figure uses replicate 1 chosen before
inspection. PNG and PDF figures are in the management report's figures directory.

The [previous management report](provenance/management_report_before_sablefish.zip)
is archived. Prior numerical-file SHA256 hashes and new validation records
are retained under provenance/ and validation/. This local addition leaves the
existing technical reports and numerical results intact.
