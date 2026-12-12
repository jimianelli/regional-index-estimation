# Testing assumptions for region-specific indices

[Estimation robustness across scenarios](scenarios/robustness/report.html) · [Browse all four scenarios](scenarios/index.html) · [Open the baseline report](report.html)

**Current evidence:** [30 paired realizations per operating pattern](scenarios/replicated_30/report.html) now compare A, B and C under all four truths, including covariance estimation under constant biomass. The local data, fitting scripts and figures retain the original illustration and its five baseline replicates.
The updated report reads the repeated-study summaries for current conclusions. Commands below reproduce the original example; use the repeated-study instructions for the 30-realization experiment.


Across the 30-realization experiment, summed-survey fitting (B) has the smallest equal-weight mean total percentage RMSE: **4.96%**, compared with **6.24% for A** and **6.36% for C**. A and B remain closely matched for the largest scenario-specific mean error. Covariance fitting improves redistribution relative to A, while stable-region errors and conditional undercoverage limit its broader advantage. These conclusions retain the current log-centering convention and oracle aggregate CV; matched-centering and estimated-CV sensitivities are priorities.

The research objective is to identify **estimation assumptions that remain reliable when the true regional biomass pattern is unknown**. This directory contains scenario 1, the constant-biomass baseline for a four-hypothesis comparison of regional-index estimation. The other cases impose [west-to-east redistribution](scenarios/west_to_east_50pct_2000_2010/report.html) with a constant total, [regional fishing depletion](scenarios/fishing_depletion_west_high_central_mid_east_zero/report.html) with a declining total, and [growth from reduced fishing and increased recruitment](scenarios/recruitment_growth_west_constant_central_east_increasing/report.html) with Western biomass constant and Central and Eastern biomass increasing.

The baseline retains annual observations for Alaska pollock during 1980–2026, exactly five simulated replicates and 20 native `rema` fits (15 regional + 5 combined). Its figure displays only preselected replicate 1. The three changing-biomass examples each reuse that replicate's observation errors and add the joint covariance method. The [cross-scenario comparison](scenarios/robustness/report.html) evaluates the sensitivity of independent regional fitting, survey aggregation and joint covariance fitting to those prescribed mechanisms. The synthesis now estimates performance and Monte Carlo uncertainty from 30 paired realizations per pattern. Broader severity, CV and mixtures of processes remain future tests; identifying biological causes requires supporting process data.

From this directory:

```sh
Rscript R/run_simulation.R > output/run.log 2>&1
Rscript R/compute_intervals.R
Rscript R/make_figure.R
quarto render report.qmd
Rscript R/verify_outputs.R
```

Dependencies: R, rema 1.2.0 (installed native library), TMB, ggplot2, patchwork, knitr, rmarkdown, Quarto. Exact R/package versions and installed REMA hashes are recorded in `provenance/`. `config.R` controls the biomass scale, seed, observation CV, and diagnostic thresholds; the authorized run has five replicates. Re-running replaces only this study's generated files.

- `report.html`: rendered readable results and conventions.
- `report.qmd`: editable report; reads saved results, does not refit.
- `R/run_simulation.R`: generation, 20 native fits, diagnostics and summaries.
- `R/make_figure.R`: one-replicate figure source.
- `R/compute_intervals.R`: exact Gaussian conditional-state uncertainty and 90% pointwise bands for replicate 1; no new fitting or simulation. To revise only the figure, start with this script rather than rerunning the simulation.
- `output/replicate_01_intervals90.csv`: all 94 yearly method-specific bounds and truth-containment flags; the corresponding summary and interval-validation text are alongside it.
- `data/`: paired observations, truth, known variance, input CV and implied reporting SE.
- `output/fits/`: 20 portable numeric fit records, including exact REMA input and optimizer output; recreate a live model using `rema::fit_rema(record$input)`.
- `output/fit_diagnostics.csv`: all optimizer and Hessian flags, warnings and process variance.
- `output/process_variance_profile.csv`: same-objective diagnostic evaluations at fixed process SD values; these are not additional simulation or estimation scenarios.
- `output/fit_estimates.csv` and `output/total_estimates.csv`: native point estimates and raw delta/Wald uncertainty, with explicit validity flags.
- `output/replicate_comparison.csv`: 10 replicate-by-method summaries.
- `output/figures/replicate_01_comparison.png` and `.pdf`: exportable figure.

The source and report text have been updated to describe the four-scenario study; the original observations, fitted results and figures are retained. Earlier scenario-preservation manifests record their creation-time document versions.

Raw uncertainty columns are retained for audit. The revised figure displays 90% pointwise conditional bands using exact Gaussian states at each saved fitted process variance. A propagates independent area distributions through their nonlinear sum; B exponentiates Gaussian quantiles. Bands exclude process-variance estimation uncertainty. Both enclose truth 3 in all 47 displayed years, a one-run containment count rather than empirical coverage. Native log centering differs from mean-unbiased survey generation; see report before interpreting bias or movement effects.
