# Testing assumptions for region-specific indices

Alaska pollock · identifying estimation assumptions robust to unknown biomass patterns

The central research objective is to identify estimation assumptions that provide reliable regional and total biomass estimates when the underlying biological pattern is unknown. The [robustness comparison](scenarios/robustness/report.html) evaluates independent regional fitting, aggregation before fitting, and joint covariance fitting across contrasting truths. Estimator robustness and biological cause identification are separate questions.

This outline records the original scenario-1 design alongside the completed [30-realization experiment](scenarios/replicated_30/report.html), which compares A, B and C under all four truths. The [scenario overview](scenarios/index.html) links the constant baseline, conserved-total redistribution, fishing depletion, and regional growth from reduced fishing and increased recruitment. Each operating hypothesis specifies the truth separately from the estimation methods.

## Original baseline operating scenario

- Five independent replicates, annual surveys in 1980–2026 (47 years).
- Western, central, and eastern areas each have constant true biomass of 1 relative unit; total is 3.
- Each survey measures absolute biomass within its own area on this relative scale. The exercise is not a calibrated pollock assessment and uses no tonnes.
- Observation CV is 30%, with independent mean-unbiased lognormal noise across areas, years, and replicates. Seed: 20260918.
- No biomass process variation, redistribution, movement, missing surveys, or auxiliary CPUE.

## Original baseline estimation applications

Both applications use exactly the same observations within each replicate.

1. **A — fit areas, then sum:** three independent native REMA fits to complete area time series; sum their estimated biomasses by year.
2. **B — sum surveys, then fit:** sum area observations each year, propagate known generating variances, and fit native REMA once to the combined series.

The known generating CV is 0.30 per area and 0.30/sqrt(3) for the sum. Native REMA's log-centered observation convention and exponentiated log-state output remain unchanged and differ from the arithmetic-mean convention of the generating surveys. The report documents this mismatch.

## Deliverables and evaluation

All five replicates have numerical summaries, saved paired input data, model records and diagnostics. Only replicate 1, selected in advance, is plotted. The revised figure includes 90% pointwise conditional bands for both total curves, with fitted process variances held fixed and independent area uncertainty propagated through the sum. Both enclose true total 3 in all 47 displayed years; this is one-run containment, not empirical coverage. Summaries include mean signed error, RMSE and terminal estimates; five replicates are an initial demonstration. Boundary process-variance results and optimizer/Hessian flags remain visible, and bands omit process-variance estimation uncertainty.

## Scope of the four-scenario comparison

The changing-biomass scenarios reuse baseline replicate 1's observation errors to compare independent regional REMA (A), summed-survey REMA (B), and joint covariance REMA (C). Scenario 2 conserves total biomass during west-to-east redistribution; scenario 3 imposes regional fishing depletion and a declining total; scenario 4 holds Western biomass constant while Central and Eastern biomass increase through reduced fishing and increased recruitment.

Covariance describes shared net regional changes. Distinguishing movement, fishing and recruitment as causes requires explicit demographic information in addition to biomass trajectories. The completed repeated study uses 30 independent error realizations per pattern, with errors paired across scenarios and methods. It extends the original five baseline draws and includes covariance fitting under constant truth. Evaluation includes total and regional proportional error, stable-region changes, conditional-band coverage, numerical flags, and Monte Carlo uncertainty. Equal-weight average error and the largest scenario-specific mean error summarize two aspects of robustness. Wider change severity, survey CV, mixtures of biological processes and missing survey years are future operating-model extensions.
