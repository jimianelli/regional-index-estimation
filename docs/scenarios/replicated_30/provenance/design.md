# Replicated comparison design

This experiment runs 30 independent observation-error realizations for each of
four fixed operating patterns: constant biomass, west-to-east redistribution,
regional fishing depletion, and Central/Eastern growth with stable West. It
holds the earlier truth equations, 1980–2026 annual surveys, regional CV 0.30,
observation independence, and arithmetic-mean-unbiased lognormal generation
fixed. The Mersenne-Twister stream with seed20260918 reproduces the five earlier
baseline replicates exactly and extends it by25. Each replicate's errors are
paired across the four truths and the three estimation methods.

Method A fits three regional random walks and sums their biomass estimates.
Method B fits one random walk to the summed indices with the same oracle
aggregate CV convention. Method C estimates a full positive-semidefinite
regional process covariance. All retain zero drift, native log centering,
extra observation CV1e-7, initial log-state prior N(10,1e6), and exponentiated
log-state means as point estimates. Thus the experiment compares480 native
single-series fits and120 joint fits, yielding360 method-realization results.

Native optimizer failures are retained in diagnostic records. A deterministic
exact Gaussian marginal-likelihood rescue addresses actual numerical failures
while retaining the same statistical model. The joint fit uses deterministic
multistart optimization and numerical refinement, with independent covariance
space checks and changes of Cholesky ordering when needed. Rank-zero and
rank-deficient covariance are allowed. Original optimizer status, rescue or
refinement, final validation, and covariance rank are separate diagnostics.

The primary score is replicate-level total percentage RMSE: the square root
of the mean squared annual proportional error, multiplied by100. Each
scenario/method is summarized by its mean over30 replicates, with Monte Carlo
SE sd(score)/sqrt(30) and an approximate95% t interval. Annual estimates are
correlated and are kept within their replicate. Paired differences subtract
methods fitted to identical observations before calculating their Monte Carlo
uncertainty. Secondary measures include signed/terminal error, equal-region
percentage RMSE, endpoint errors divided by initial true biomass, and false
change in truly stable regions. A10% initial-biomass threshold summarizes
large false changes; it is a descriptive tolerance rather than a statistical
significance threshold.

Across patterns, the average gives each of the four patterns equal weight.
The adverse-performance summary is the largest scenario-specific mean score.
Its uncertainty is assessed by5000 bootstrap resamples of whole replicate
vectors, preserving pairing across methods and scenarios (seed20260920).
These weights and the finite scenario set are explicit design choices, not
estimated probabilities of unknown biological processes.

Conditional90% pointwise biomass intervals retain all within-year state
covariances while holding fitted process parameters fixed. Total intervals
integrate the independent or correlated lognormal sums; scalar combined
intervals exponentiate Gaussian limits. Reported coverage averages30
replicate-specific yearly containment proportions, with Monte Carlo SE based
on those30 independent proportions. These intervals omit process-parameter
estimation uncertainty. Coverage evaluation describes their actual behavior
under the experiment and does not validate them as full-uncertainty intervals.

The 30-replicate comparison extends evidence about robustness to observation
noise under these four prescribed truths. Additional biological patterns,
uncertain or correlated survey errors, matched centering, and full-parameter
uncertainty remain distinct extensions.
