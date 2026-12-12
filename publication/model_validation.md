# Scientific-output release checks

Publication date: 2026-12-11. Scientific content: 2026-09-21.
Scope: publish the completed working paper and supporting reports with their
existing numerical results. Navigation and reading formats are the release changes.

| Gate | Result | Evidence |
|---|---|---|
| New C++ compilation or RTMB graph construction | Not applicable | Publication reuses the completed models and saved outputs; zero model fits are rerun. |
| Existing final gradient/score checks | Pass | All reported final scores and gradients in the three replicated experiments are below 1e-4; values below. |
| Existing Hessian and boundary checks | Qualified pass | Joint diagnostics report positive-definite optimization Hessians. Process covariance boundary flags and exact Gaussian native rescues remain part of the evidence; these are distinct from a full-rank process covariance. |
| Scientific preservation | Pass at build | The build records source-file hashes before and after packaging. Scientific text, figures, data and model results remain fixed. |
| Clean-session Quarto render | Recorded by build | The management report is rendered in an isolated copy with clean R startup and all chunks evaluated; exit code and source preservation are recorded in build.json. |
| Public-file credential/path audit | Recorded by validator | validate_site.py checks staged text and linked ZIP text members; findings are counts and filenames, without exposing values. |

## Final numerical records

These values were independently read from each experiment's saved diagnostic
CSV files. They describe the final accepted numerical solutions. Initial
optimizer status and boundary flags remain available in the linked records.

| Experiment | Valid native fits | Largest final log-SD score | Valid joint fits | Largest joint gradient | Process covariance boundary fits |
|---|---:|---:|---:|---:|---:|
| Four-pattern repeated study | 480/480 | 1.09e-6 | 120/120 | 8.32e-8 | 120/120 |
| Longnose skate | 120/120 | 5.55e-7 | 30/30 | 1.54e-8 | 28/30 |
| Sablefish | 120/120 | 1.57e-6 | 30/30 | 3.48e-8 | 29/30 |

The four-pattern study has 64 initial native Hessians flagged as non-positive
definite and 135 final native fits at the process-variance boundary. Exact
Gaussian rescue and boundary-score checks support the final validity records.
A blanket claim of regular Hessians for every initial fit would misstate this
history. Joint optimization Hessians are positive definite while process
covariance matrices frequently have reduced rank. The manuscript preserves the
associated limitations: uncertainty intervals condition on fitted process
parameters, and estimation of those parameters adds another source of uncertainty.

The sablefish source is an exploratory spatial model. Its predicted relative
population numbers are fixed generating trajectories for the simulation. The
publication evaluates index reconstruction and preserves the distinction from
biomass, movement-rate estimation and adopted management advice.
