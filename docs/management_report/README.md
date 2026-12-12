# Management synthesis

Open [report.html](report.html). The editable source is [report.qmd](report.qmd).

This standalone working paper explains the existing regional-index simulation
for a fisheries management audience. It preserves all prior study reports,
models and results. Its purpose is to connect robust biomass estimation with
the evidence needed for biologically-informed recommended distributions
(BRDs), while separating completed estimation tests from proposed tests of
BRDs and management outcomes. The Longnose skate section adds an initial
evaluation of regional shares under irregular sampling.

## Sources and scope

Numerical results are read from the completed
[30-simulation study](../scenarios/replicated_30/report.html).
The additional [Longnose skate experiment](../scenarios/longnose_skate_irregular/README.md)
uses the supplied predictions as fixed trajectories and generates 30 paired
survey histories in the 16 observed years, with region/year-specific CVs.
It compares historical reconstruction, regional shares and a flat 2026–2028
carry-forward benchmark. Its source is Cronin-Fine, L. (2026), *Assessment of
the Skates Stock Complex in the Gulf of Alaska*, North Pacific Fishery Management
Council, Anchorage, AK, Table 18-6 (PDF page 18). Values are biomass in tonnes.
The supplied [September 2026 assessment](https://drive.google.com/file/d/1xF0wwPH9QOCBplQA2VrFb6wNGKh-PxZ0/view)
is circulated for peer review; the bibliography links the Council's SAFE library.

The additional [sablefish experiment](../scenarios/sablefish_ai_ebs_goa/README.md)
uses exact regional longline RPN predictions from Cheng and Goethel's three-region
spatial model, with the companion FAA appendix providing survey-design context.
Thirty paired histories retain the staggered AI/EBS/GOA calendar through 2025.
Separate and linked fits keep missing cells missing; a carry-forward total is an
explicit point-estimate comparator. RPN measures relative numbers, with biomass
conversion requiring additional assumptions. Source models were prepared for
scientific review and provide conditional test histories.

The report and seven figures consume saved results; rendering runs no models.
The source study's assumptions, statistical scores and uncertainty calculations
are unchanged.

The Council context uses the October 7, 2025 motion, Sara Cleaver's October
staff presentation, the supplied example BSAI Plan Team/SSC table, the October
newsletter and the December 2025 SSC final report. The December report records
deferral of BRD consideration to the 2026 assessment cycle. The synthesis makes
no claim about a subsequent 2026 outcome. The example table has placeholder
years and is described as illustrative.

Copies of the source PDFs, including both sablefish appendices, are retained in [sources](sources/), with original
URLs in the bibliography or source-verification record and hashes in the provenance manifest. Relevant
table/slide pages were visually inspected as well as text-extracted.

## Rebuild

From this directory:

~~~sh
Rscript R/make_figures.R
Rscript ../scenarios/longnose_skate_irregular/R/make_figures.R
Rscript ../scenarios/sablefish_ai_ebs_goa/R/make_figures.R
quarto render report.qmd
python3 R/validate_report.py
~~~

The skate and sablefish figure scripts locate their saved inputs relative to their own paths.

R and ggplot2 create the figures. Quarto and knitr render HTML. Python's
standard library checks the rendered HTML, embedded images, local links,
cross-references and preservation hashes. Figure means and intervals are
independently checked against replicate-level records.

## Files

- [Report](report.html) and [editable source](report.qmd).
- [Figure script](R/make_figures.R); PNG/PDF copies in figures/.
- [Original figure validation](figures/figure_validation.csv) and
  [sablefish figure validation](../scenarios/sablefish_ai_ebs_goa/validation/figure_checks.csv).
- [Independent sablefish result audit](../scenarios/sablefish_ai_ebs_goa/validation/review_results.json).
- [Report and preservation validation](provenance/report_validation.json).
- [Validation and accessibility scope](provenance/validation.md).
- [Prior-file baseline](provenance/prior_files_sha256.csv).

The manuscript uses a focused working-paper structure, rather than a full
SAFE assessment template. Existing Quarto conventions are retained; an asar
migration would add work without improving this synthesis. Saved model outputs,
report inputs and rendered artifacts maintain the existing provenance chain.
