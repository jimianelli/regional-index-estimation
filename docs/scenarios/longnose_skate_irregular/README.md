# Longnose skate: irregular surveys

The new section is in the [management report](../../management_report/report.html#sec-longnose). This folder contains the reproducible simulation and all saved results. Earlier study results remain unchanged, and a ZIP snapshot preserves the management report before this addition.

## Source and experiment

The user supplied a table and screenshot on 21 September 2026, then identified the source as **Cronin-Fine, L. (2026). Assessment of the Skates Stock Complex in the Gulf of Alaska. North Pacific Fishery Management Council, Anchorage, AK.** Available from the [SAFE reports library](https://www.npfmc.org/library/safe-reports/); the [full assessment supplied by the user](https://drive.google.com/file/d/1xF0wwPH9QOCBplQA2VrFb6wNGKh-PxZ0/view) is the September 2026 version circulated for peer review. **Table 18-6, PDF page 18**, reports regional biomass in **tonnes (t)**. All 585 numeric or missing fields match the retained transcription. The [image](data/source_longnose_table.png), [readable transcription](data/source_longnose_raw.txt) and [tidy CSV](data/source_longnose.csv) retain all values, including supplied 95% bounds.

The assessment describes scaling regional REMA proportions by a separately fitted Gulf-wide REMA total to obtain regional biomass for BRDs. These reported model estimates provide the fixed simulation trajectories. The source table includes rows through 2028, although its caption describes 1990–2026; the experiment retains the actual rows and separates the final three forecast years. A [source-verification record](../../management_report/provenance/longnose_source_verification.json) links the citation, source PDF and unchanged data.

Annual predicted indices define fixed generating trajectories for 1990–2028. Observations occur together in the three regions in 1990, 1993, 1996, 1999 and alternate years from 2003 through 2025: 16 occasions and 48 regional observations per replicate. Thirty replicates use seed 20260921. Each uses new independent errors, the supplied CVs, and identical observations across estimators. Historical gap years remain missing. The source's 2026–2028 predictions are flat and define a separate carry-forward benchmark.

For supplied predicted index b[r,t] and observed CV c[r,t], the generator is

    s²[r,t] = log(1 + c[r,t]²)
    log(y[r,t]) = log(b[r,t]) - s²[r,t]/2 + s[r,t] z[r,t]
    z[r,t] ~ independent Normal(0,1), at observed cells only.

Therefore E[y[r,t]]=b[r,t] and CV[y[r,t]]=c[r,t]. The original observed indices are source context, rather than additional fitting data. Source prediction intervals are excluded from the generator and likelihood.

## Estimation

All fitted models retain the earlier study's annual zero-drift log random walk:

    x[t] = x[t-1] + w[t],    w[t] ~ Normal(0,Q)
    log(y[t]) = H[t] x[t] + e[t],    e[t] ~ Normal(0,R[t])
    R[t] = diag(log(1 + (CV[r,t] + 1e-7)²)), for observed regions
    x[1990] ~ Normal(10, 1e6 I).

H selects observed regions. An unsurveyed year has a process prediction and no measurement update. Across a gap of d years, process variance accumulates as dQ. Historical output is smoothed using all observed years. Output after 2025 is a forecast.

- **A, separate regions:** native rema 1.2.0 fits each regional series; regional point predictions exp(E[x|y]) are summed.
- **B, combined survey:** sums the three observations at survey years and fits one native REMA series. The combined CV uses sqrt(sum((CV*b)²))/sum(b), the exact generating variance under independent regional survey errors. This precision uses the fixed generating trajectory, as in the preceding study. The summed observation is approximated as lognormal when fitting.
- **C, linked regions:** RTMB fits all regional series jointly with Q=LL', freely estimated across six covariance parameters, permitting zero and reduced-rank Q. Multistart optimization and covariance-space boundary checks are retained. A Kalman filter integrates the Gaussian states exactly; an independent dense Gaussian calculation checks likelihood, conditional means, covariances and derivatives.

The fitting convention centers log observations on the log state, while the generator centers surveys on the arithmetic mean. This retained mismatch is consequential at high CV. It is explicitly described in the report and [design notes](provenance/design.md); matching the two conventions remains a necessary sensitivity comparison. The point predictions follow the earlier study's median-based convention.

## Performance and uncertainty

Each replicate's score is sqrt(mean((100*(estimate/reference-1))²)). Regional share errors use 100*(estimated regional fraction-reference fraction), in percentage points. Scores are calculated for all historical years, survey years, historical gap years and the three forecast years, then averaged across 30 replicates. These groups overlap, and the three flat forecast point errors repeat the 2025 endpoint error. Paired differences match the replicate histories before calculation. Approximate 95% Monte Carlo intervals use the standard deviation of the 30 scores or paired differences divided by sqrt(30), with a t critical value (29 degrees of freedom).

Conditional 90% total intervals use the previously validated lognormal-sum integration module, including the within-year regional covariance. The interval estimates fix fitted process parameters. Source-table 95% intervals have a separate meaning. All 3,510 total intervals passed numerical integration checks. Forecast coverage is descriptive for a fixed, flat reference; it does not establish performance when future biomass changes.

Historical total RMSPE is A=8.97%, B=8.41% and C=8.08%. The C−A paired difference is −0.90 percentage points (95% Monte Carlo interval −1.59 to −0.21); C−B is −0.34 (−0.77 to +0.10). In West, the reference decline during 2019–2025 is 61.1%, while the average estimated decline is 41.8% for A and 31.1% for C. This is a test of recovering supplied index patterns, without assigning a biological cause to them.

## Rebuild and validation

Run these commands from this directory, using R with rema 1.2.0, RTMB, TMB, ggplot2 and their dependencies:

```sh
Rscript R/prepare_data.R
Rscript R/validate_native_module.R
Rscript R/validate_covariance_irregular.R
Rscript R/run_native.R
Rscript R/run_covariance.R
Rscript R/run_intervals.R
Rscript R/summarize_results.R
Rscript R/validate_results.R
Rscript R/make_figures.R
```

Checkpoints verify input and model hashes before reuse. The interval script sources `../replicated_30/R/conditional_intervals.R` unchanged. To render the final report, run `quarto render report.qmd` from `../../management_report`, followed by `python3 R/validate_report.py` there.

The native module passed 57 checks; the covariance module passed 30 checks. These include missing observations, unequal CVs, annual process accumulation, forecasts, zero and reduced-rank covariance, analytical derivatives and independent Gaussian conditioning. All 120 native component fits and 30 covariance fits passed production numerical checks. Covariance ranks were one in 3 replicates, two in 25 and three in 2; this common boundary behavior strengthens the qualification on fixed-parameter intervals.

Source records are in `data/`; fits, annual estimates, replicate scores, paired differences, intervals and diagnostics are in `output/`. Numerical checks are recorded in `output/native_module_validation.csv`, `validation/covariance_irregular_checks.csv` and `validation/results_checks.csv` (637 passing independent results checks). The [independent review](validation/independent_review.md) records the audit scope. Figure checks are in `validation/figure_checks.csv`. The original management report is retained in `provenance/management_report_before_longnose.zip`.
