# Validation and accessibility scope

Date: 2026-09-21, updated for the sablefish case; earlier validation details retained below.
Product: standalone working paper for fisheries management discussion.
Primary deliverable: self-contained Quarto HTML with expandable figures.

| Gate | Outcome | Evidence and scope |
|---|---|---|
| Track | Pass | Focused working paper; completed biomass estimation is distinguished from future BRD and management-strategy evaluation. |
| Provenance | Pass | Existing replicated_30 results, bibliography, NPFMC PDFs and source report retained. Added the supplied skate image, 585-field checked transcription, fixed-seed simulation, model scripts and saved fits. Cronin-Fine (2026), Table 18-6 (PDF page 18), independently matches all 585 fields and confirms biomass in tonnes. The September 2026 peer-review PDF and source-verification record are retained. The pre-addition management report is archived as a ZIP. |
| Scientific consistency | Pass | Independent review checked numerical claims against saved summaries. The skate audit passed 637 checks, native and covariance modules passed 57 and 30 checks, and all 150 model fits and 3,510 conditional total intervals passed numerical checks. Figures were recomputed from replicate-level records. |
| Policy source status | Pass | Motion, staff slides and example table were read; relevant pages were visually inspected. December 2025 timing is attributed to the dated SSC final report. The example is identified as illustrative. |
| Render | Pass | HTML render and structural validation recorded in render.log and report_validation.json. |
| Preservation | Pass | SHA256 comparison verifies every file in the pre-existing study baseline; prior reports and numerical results remain unchanged. |
| Figure accessibility | Pass | Seven PNG figures checked, including visual inspection of both skate and both sablefish figures. Sablefish PDF exports were also rendered and inspected. Labels, symbols and line styles supplement color. Captions, prose references and alternative text are supplied. |
| HTML structure | Pass | Language, descriptive headings, real tables, links, image alternatives, resolved references and lightbox links checked. |
| Browser layout, keyboard and screen-reader behavior | Not Tested | The browser tool blocked the local file URL under its URL policy. Structural checks and direct figure inspection passed. Interactive lightbox, keyboard and screen-reader behavior require separate review. |
| PDF report accessibility | Not Applicable | The deliverable is HTML. PDF figure copies are supplementary exports. |

These checks describe their tested scope. They do not establish Section 508
conformance or replace agency accessibility review.

The rendered report contains seven figures with lightbox links, ten tables,
twelve cited sources and 70 checked local links. All 797 files in the pre-existing
study baseline retain their original SHA256 hashes. The skate case retains
the centering convention and known combined-survey precision from the original
comparison. It uses supplied predictions as fixed reference trajectories and
keeps historical reconstruction separate from the flat projection benchmark.

The citation update verified the title page and full Table 18-6 visually and by
text extraction. Figure 4 now identifies biomass in tonnes and attributes the
generating predictions to that table. All 113 existing skate data and numerical
output files retain their pre-citation hashes; simulations and fits were reused.


## Sablefish addition

Exact archived three-region model values and raw survey precision were checked
against the saved source arrays. The AI footprint difference from the FAA input
is recorded. The NOAA longline-survey protocol supports the EBS label; the source
uses BS. Source units are RPN in thousands, and manuscript interpretation stays
with index accuracy. Source Figure 3D.4 was visually inspected.

The native partial-survey adapter passed 159 checks. All 120 component fits and
30 covariance fits passed numerical checks; independent Gaussian likelihood and
terminal-state recomputation agreed. All 1,800 A/C intervals were valid, with
maximum integration error 3.32e-7. The independent result review reproduced
mean scores to 8.53e-14 and confirmed the paired C-minus-A contrast, covariance
ranks and terminal GOA-to-AI/EBS updates. Twenty-nine covariance matrices have
rank two; one has rank three. Conditional intervals hold process parameters
fixed. Carry-forward B has point comparisons only because inputs reuse errors.

Two new figures pass 11 checks against observations and per-replicate scores.
The historical and terminal columns use different stated scales for legibility.
Rendered HTML has seven embedded PNGs matching source bytes, seven lightbox
links, ten tables, twelve cited sources, resolved cross-references and 70 checked
local links. All 797 original-baseline files and 524 prior numerical files retain
their hashes. A pre-sablefish management-report ZIP preserves its prior version.
Browser interaction remains outside the checked scope described above.

The sablefish section now explicitly describes the omission of regional age-structure changes from REMA and its extensions, with a citation to Cheng and Goethel (2026). The paragraph was verified in the rendered HTML; report and preservation checks passed.
