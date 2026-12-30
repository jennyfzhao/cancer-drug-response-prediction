# Data acquisition

For full raw-data reproduction, download both the original response/expression inputs below and the three [matched mutation inputs](#step-13b-mutation-inputs). For aggregate verification and figure regeneration, no downloads are required. See the [reproduction guide](../docs/reproduce.md).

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

- [GDSC](https://www.cancerrxgene.org/): GDSC2 fitted dose-response table and cell-line details; record exact release, filenames and COSMIC-to-DepMap mapping. Use a separate validation cohort, not a pooled response scale.
- Published pathway signatures: may be considered as a separate comparison after the core-component expression module analysis.

## Provenance

Record download dates, actual releases, exact names and dataset citations in the research log. The audit records byte sizes and SHA-256 hashes. Check current provider terms before publishing any derived data; do not redistribute raw or row-level data by default.

## References

- DepMap: https://depmap.org/portal/ ; release 26Q3.
- DepMap mapping guide: https://depmap.org/portal/data_page/
- Corsello et al. (2020), *Nature Cancer*, DOI: https://doi.org/10.1038/s43018-019-0018-6
- PRISM dataset: https://doi.org/10.6084/m9.figshare.9393293.v4


## Step 13B: mutation inputs

Download the following from the **same DepMap Public 26Q3 release** in [DepMap Downloads](https://depmap.org/portal/data_page/?tab=allData). Review applicable terms before downloading.

Save the original filenames in `data/raw/depmap_26q3/`:

- `OmicsSomaticMutationsMatrixHotspot.csv` — genotyped per-gene hotspot mutation calls (0, 1, 2 as defined by release README; collapse 1/2 to presence only after validating actual matrix semantics).
- `OmicsSomaticMutationsMatrixDamaging.csv` — genotyped per-gene damaging calls (LikelyLoF-based; same documented coding).
- `OmicsProfiles.csv` — metadata linking sequencing profiles to model IDs and default profile flags.

These filenames and coding rules are documented in the downloaded 26Q3 README under the Mutations pipeline. Prefer these matrices over the large variant-level MAF-like table for the initial comparison. Once the files are available, audit exact row identifiers, metadata linkage, missing calls and gene coverage; do not interpret missing rows, missing calls or absent gene columns as mutation-negative. Restrict initial modeling to appropriately covered development models and compare E01/E02a on the same rows and folds. Future holdout evaluation must use the same documented coverage policy. Raw data should remain outside Git.


The three files have been acquired in 26Q3. The E03b script verifies exact matrix identifiers, call coding, profile metadata and panel completeness, and records their file hashes in [the aggregate mutation report](../results/mutations/e03b_mutations.json). All 354 development models matched unique default profiles in both matrices; no holdout data used.
