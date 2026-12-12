# Scenario 2: west-to-east redistribution

[Open the report](report.html) · [Estimation robustness](../robustness/report.html) · [Browse all four scenarios](../index.html) · [Fishing depletion](../fishing_depletion_west_high_central_mid_east_zero/report.html) · [Recruitment and reduced-fishing growth](../recruitment_growth_west_constant_central_east_increasing/report.html)

**Current evidence:** [30 paired realizations per operating pattern](../replicated_30/report.html) now compare A, B and C under all four truths, including covariance estimation under constant biomass. The local data, fitting scripts and figures retain the original illustration.
The updated report reads the repeated-study summaries for current conclusions. Commands below reproduce the original example; use the repeated-study instructions for the 30-realization experiment.


The research seeks estimation assumptions that remain reliable when the true regional biomass pattern is unknown. This case tests biomass reconstruction when redistribution changes regional biomass while conserving the total. It complements the constant-biomass baseline, fishing-driven depletion, and growth under reduced fishing and increased recruitment. The growth case holds Western biomass constant while Central and Eastern biomass increase; movement is zero there. Shared observation errors support controlled comparisons across hypotheses, and all methods within a scenario fit the same observations.

Run commands from this directory:

```sh
Rscript R/run_simulation.R > output/run.log 2>&1
Rscript R/compute_intervals.R
Rscript R/make_figure.R
Rscript R/verify_scenario.R
quarto render report.qmd
```

`config.R` defines the one-realization scenario, 2000–2010 window, western donor, eastern receiver, and transfer of 50% of initial donor biomass. The R runner reads `../../data/simulation.rds` to reuse baseline replicate 1's saved normal deviates by year/area; it never modifies the baseline or draws extra survey noise. Its fixed seed provenance is 20260918. The fitted covariance represents shared net regional changes; identifying their biological cause requires explicit process information. The [robustness comparison](../robustness/report.html) places this case alongside constant, declining and increasing total biomass. The completed 30-realization experiment estimates performance and its Monte Carlo uncertainty under all four patterns. Varied change severity, CV and mixed processes are the next tests of wider robustness.

Truth, observations, known arithmetic variance, implied reporting SE and four native REMA fit records are stored under `data/` and `output/`. Native point estimates are retained. Conditional 90% bands hold each fitted process variance fixed; they omit variance-estimation uncertainty. Their annual truth-containment indicators are not empirical coverage from repeated simulation.

The main deliverables are `report.html` and `output/figures/redistribution_01_comparison.png`. Editable sources accompany them. `provenance/baseline_hashes_before.csv` records the baseline files at scenario creation, including the original document versions. Subsequent authorized text updates add the four-scenario framing while preserving numerical inputs, fitted results and figures. Current validation retains that manifest and explicitly allows the named document and validator revisions, plus Finder metadata. It continues to check every protected numerical asset against the original hashes. The refreshed native and covariance checks pass using the saved fits.
