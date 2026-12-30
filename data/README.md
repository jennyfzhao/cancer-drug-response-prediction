# Data acquisition

## Phase 0 (download manually, unchanged)

1. [DepMap Downloads](https://depmap.org/portal/data_page/?tab=allData) → All Data → DepMap Public → 26Q3. Accept applicable terms if you agree. Save in `data/raw/depmap_26q3/`:
   - `Model.csv` (model metadata)
   - `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` (basal RNA expression, log2(TPM+1)).
   - Save release README/documentation locally as well if available.
2. [PRISM Repurposing](https://depmap.org/repurposing/) → Secondary screen. Save in `data/raw/prism_19q4/`:
   - `secondary-screen-dose-response-curve-parameters.csv`
   - `secondary-screen-readme.txt` and `secondary-screen-cell-line-info.csv` (supporting metadata).
   - Use the PRISM Repurposing 19Q4 deposit consistently and confirm the release in its documentation. [Dataset record](https://doi.org/10.6084/m9.figshare.9393293.v4).
3. Run `python3 src/audit_inputs.py` from the repository root.

The audit checks SHA-256, size, candidate headers and counts of unique model IDs among Trametinib curves with finite AUC, metadata and expression. It reports duplicates and default profile selection. These are potential cohort counts, not the final curated cohort. The script intentionally stops when expected columns are absent; inspect the actual header rather than guessing.

## Later (do not download yet unless needed)

- Same DepMap 26Q3 release: search for the somatic mutation table (historically `OmicsSomaticMutations.csv`) and its release documentation; confirm the exact filename and mutation coverage metadata. A missing variant is not automatically wild type.
- [GDSC](https://www.cancerrxgene.org/): GDSC2 fitted dose-response table and cell-line details; record exact release, filenames and COSMIC-to-DepMap mapping. Use a separate validation cohort, not a pooled response scale.
- Pathway signatures: choose a versioned, documented source after coverage is established.

## Provenance

Record download dates, actual releases, exact names and dataset citations in the research log. The audit records byte sizes and SHA-256 hashes. Check current provider terms before publishing any derived data; do not redistribute raw or row-level data by default.

## References

- DepMap: https://depmap.org/portal/ ; release 26Q3.
- DepMap mapping guide: https://depmap.org/portal/data_page/
- Corsello et al. (2020), *Nature Cancer*, DOI: https://doi.org/10.1038/s43018-019-0018-6
- PRISM dataset: https://doi.org/10.6084/m9.figshare.9393293.v4
