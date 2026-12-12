# Three-region sablefish source extraction

Source: Cheng, Matthew LH., and Daniel R. Goethel. 2026. *Appendix 3D: Results of Spatial Stock Assessment Models for Alaska Sablefish.* Appendix to the 2026 Alaska sablefish CIE review materials.

- User-supplied document: https://drive.google.com/file/d/1THLx-2Fz4Kec5p-IruDkmpc2GLh4CsgR/view
- Public source repository: https://github.com/dgoethel-noaa/2026_Sablefish_CIE
- Pinned commit: `53b7a353fcb618a87e2a31cba93e2ff64e5fab5c`.
- Source model folder: `Model Runs/Spat_Mods/26.3a_Spat_3Reg`.
- Download URLs, sizes, and SHA-256 hashes are in `download_list.json`.

The downloaded Appendix 3D PDF already in `management_report/sources/goethel_spatial_model.pdf` is byte-identical to the repository's `Documents for Review/Appendix 3D_Spatial_Model_Final.pdf` (7,924,985 bytes; Git blob SHA-1 `9e872df5ee9a95d427793de656718da1022c0204`). The repository labels this a final spatial model for the review; Appendix 3D describes it as a research tool and identifies retrospective instability. Its status differs from operationally adopted management advice.

Run `Rscript extract_source.R` in this directory to reproduce the three CSVs. Extraction reads stored arrays and diagnostics; it neither evaluates the downloaded model functions nor fits a new stock assessment.

## Tables

`annual_indices.csv` contains the domestic longline survey expectation, the actual survey observations, and their design-based precision, for every source model year (1960–2025). Source array region order is BS, AI, GOA, and survey fleet 1 is the domestic longline survey. Rows are exported AI, BS, GOA. Missing observations remain missing. Column `cv` is `sqrt(expm1(design_log_sd^2))`. The source's misleadingly named `ObsSrvIdx_SE` is the standard deviation on the log scale, as documented by source script lines 204–206. The reference stock-assessment fit uses 1.5 times that input log SD (line 220); both the raw design and inflated fitted values are preserved. The intended REMA simulation uses the raw design CV.

Units are relative population numbers (RPN), in thousands, consistent with Appendix 3C figures 3C.1 and 3C.7. RPN tracks survey-selected numbers and has its own catchability. Its regional sum and proportions represent an index, rather than biomass or biomass proportions. In the saved three-region model, domestic survey catchability is 7.122559 across all regions and years, survey timing is half-year, and sex-specific selectivity is shared across regions and constant through time.

`annual_biomass_context.csv` separately preserves total biomass, spawning biomass, and recruitment from the reference model on their original source scale. These are contextual model outputs, not observations or the generating trajectories selected for the RPN simulation. Their scale is deliberately left explicit in column names rather than inferred from RPN units.

`stored_model_diagnostics.csv` records optimizer convergence 0, positive-definite Hessian, and maximum stored gradient 3.699798e-7, along with model dimensions and input flags. There are 723 estimated parameters. This is verification of saved diagnostics, rather than a fresh model convergence check.

## Survey timing and geography

Actual domestic survey observations occur in:

- AI: 1996–2022, even years (14 observations).
- BS: 1997–2023, odd years (14 observations).
- GOA: 1990–2023 annually, plus 2025 (35 observations).

Thus 2024 contains no regional survey observations, and the 2025 survey informs only GOA. A 1996–2025 simulation window contains 57 survey observations. There is no year with all three regions observed simultaneously.

The source labels the Bering Sea region `BS`. NOAA's [survey reports](https://www.fisheries.noaa.gov/alaska/science-data/alaska-sablefish-longline-survey-reports) and [survey protocol](https://www.fisheries.noaa.gov/resource/document/survey-protocol-alaska-sablefish-longline-survey) identify the domestic survey area as the eastern Bering Sea upper continental slope and confirm sampling since 1997. The report may therefore display `EBS (BS in the source model)`. This is a longline index, distinct from the EBS shelf trawl survey.

The three-region source input has `drop_WAI_LLS=0`, `do_LLS_carry=0`, and `do_carry_FAA=0`. It retains the source's western-AI index contribution. The final fleets-as-areas input for Appendix 3C has `drop_WAI_LLS=1`. Comparing exact stored observations confirms identical BS and GOA index series across the two inputs, but different AI values. The simulation therefore consistently uses the three-region input, predictions, and calendar. Appendix 3C supplies context on survey scheduling and aggregation; its AI input is not substituted into this reference model.
