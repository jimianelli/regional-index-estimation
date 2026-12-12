# Regional index estimation

[**Read the management report**](https://jimianelli.github.io/regional-index-estimation/management_report/report.html) · [Technical reports](https://jimianelli.github.io/regional-index-estimation/technical-reports.html) · [Site home](https://jimianelli.github.io/regional-index-estimation/)

This working paper compares regional-index estimation assumptions under movement,
local depletion, regional growth and staggered survey sampling. It includes the
four-pattern, 30-simulation comparison and the Longnose skate and sablefish cases.

Scientific content is dated September 2026. This public sharing edition was
prepared December 11, 2026. The management report distinguishes estimation
performance from stock-specific biological advice and harvest decisions.

## Reading package

`docs/` preserves the report collection's relative paths. It contains the rendered
management and technical reports, readable reproduction guides, and their linked
figures, code and numerical downloads. Source manuscripts and bibliographies
remain alongside the reports. The source-document index links to original public
documents. Large source assessment binaries and unlinked model caches remain in
the original study archive.

The publication build renders the management report in an isolated clean session,
retains the technical report editions, converts linked Markdown guides to HTML,
and adds shared navigation. The underlying study files and results remain fixed.
The repository is a publication bundle; full model regeneration uses the original
study tree and the dependencies described in its reproduction guides.

## Build and validate

With Quarto, R and the original study available:

```sh
python3 scripts/build_site.py --source /path/to/testing_assumptions_region_specific_indices
python3 scripts/validate_site.py
```

For a reading-package check, the second command requires only Python's standard
library. GitHub Pages serves `main:/docs`. Commits should contain a complete
validated publication bundle.

After deployment, verify the public files against the release hashes (requires
`curl`):

```sh
python3 scripts/verify_live.py --base https://jimianelli.github.io/regional-index-estimation/
```

Publication evidence is in `publication/`: source hashes, clean-render outcome,
model diagnostic review, static link and credential scan, and release hashes.
Interactive browser observations and accessibility limits are recorded separately.
The repository's `wiki/README.md` outlines permanent documentation for data,
survey histories and assessment changes.
