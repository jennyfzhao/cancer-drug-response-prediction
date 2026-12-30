# Research log

## 2026-12-30 — Project setup

- Question: Can pathway-informed features predict trametinib sensitivity beyond tissue-of-origin?
- Decision: Begin with PRISM dose-response and DepMap expression/metadata because model identifiers facilitate integration; postpone mutations and GDSC until feasibility is checked.
- Status: Data not downloaded or audited yet.
- Next: Download files using data/README.md; record releases and run audit.

## Template for future entries

- Date / experiment ID:
- Biological question and prespecified hypothesis:
- Inputs, release versions and configuration:
- Command and commit:
- Observed results (link tables/figures):
- Interpretation, uncertainty and limitations:
- Decision and next experiment:

## 2026-12-30 — Phase 0 feasibility and screen audit

- Inputs: DepMap Public 26Q3 Model.csv, protein-coding RNA-seq expression and downloaded release README; PRISM 19Q4 secondary curve fits plus metadata and README.
- Commands: `python3 src/audit_inputs.py`; `python3 src/audit_screens.py`.
- Observed: 923 exact trametinib rows, all with finite AUC; 911 rows with ACH identifiers across 478 distinct models, all matched to metadata; 476 matched to default model expression profiles (99.6%). 433 models have repeated curves.
- Investigation: these repeated measurements occur across HTS002 and MTS010, with no duplicate eligible model within either screen. The PRISM README identifies MTS010 as a technical redo and recommends it when available.
- Screen comparison: 466 HTS002 and 445 MTS010 STR-passing models with valid identifiers and finite AUC; 464 and 443 respectively also match metadata and expression. Among 433 paired models, Spearman rho = 0.790 and median absolute AUC difference = 0.116. Median AUC is 0.731 versus 0.864, respectively. These differences are descriptive and not proof of causal screen effects.
- Provisional decision: MTS010-only primary cohort to avoid mixing screen batches; use paired HTS002 for technical sensitivity analysis, not independent validation. Evaluate curve fit quality before locking inclusion rules. Median R² is 0.387 for MTS010 and 0.492 for HTS002; avoid arbitrary fit-quality exclusions before examining distributions and source methods.
- Cohort contains uneven lineages (e.g. lung 89, skin 36, pancreas 30). Six known patient IDs have multiple models in the MTS010 overlap; use patient-aware grouping when possible. Verify which lineages represent cancer models before eligibility is finalized.
- Outputs: [feasibility](../results/audit/feasibility.md) and [screen comparison](../results/audit/screen_comparison.md).
- Next: investigate response distributions, fit-quality flags and cancer-model eligibility, then define cohort and split strategy before modeling.

## 2026-12-30 — Step 8: candidate cohort and curve-fit QC

- Command: `python3 src/audit_cohort.py`; synthetic checks: `python3 -m unittest discover -s tests` (8 passed).
- Inputs and screen: same release files and MTS010 preference as the phase 0 audit.
- Candidate eligibility: require exactly one default expression profile, model metadata, cell-line type, nonblank disease/lineage/DepMap model type, no explicitly non-cancerous disease or annotated engineering. Missing OncoTree code alone does not exclude a model because the DepMap README permits custom model types.
- Observed: 445 STR-passing finite-AUC MTS010 models before metadata/expression QC; 2 missing or nonunique default expression profiles and 1 explicitly non-cancerous fibroblast excluded; 442 provisional cancer cell-line candidates across 21 lineages. Four models with missing OncoTree codes have explicit cancer-related disease annotations (two Rhabdoid Cancer and two SMARCA4-deficient undifferentiated tumor). All candidates have a patient identifier; six identifiers are shared by multiple models.
- Response: fitted AUC median 0.864 (Q1 0.655, Q3 1.000); curve-fit R² median 0.386 (Q1 0.094, Q3 0.645). No missing R², but the supplied parameter file does not contain the convergence column described in its README.
- Sensitivity: minimum curve R² of 0, 0.25, 0.50 and 0.75 retains 388, 272, 179 and 68 models respectively. Median AUC shifts toward lower values as filtering becomes stricter. Thus thresholding is potentially selection-biased rather than a neutral QC operation. These cutoffs were explored descriptively, not chosen using predictive performance.
- Decision pending: recommend retaining all 442 candidates for the main endpoint analysis and prespecifying fit-threshold sensitivity analyses, subject to confirming source endpoint interpretation and eligibility before freezing grouped splits. Shared patient/sample identifiers must stay within a single split.
- Outputs: [QC audit](../results/audit/cohort_qc.md) and [aggregate JSON](../results/audit/cohort_qc.json). No model-level data are exported. No predictive model has been fitted.

## 2026-12-30 — Step 9: freeze cohort and evaluation protocol (v1)

- Decision: retain all 442 QC-eligible MTS010 cancer cell lines with no curve-fit R² cutoff; use continuous fitted viability AUC. Use R² ≥ 0 and ≥ 0.5 as prespecified predictive sensitivity subsets, without changing the group assignments.
- Commands: `python3 src/freeze_cohort.py`; `python3 -m unittest discover -s tests` (12 tests passed). The script checks the raw CSV hashes, regenerates eligibility, and locks the outcome-blind split using the versioned protocol and assignment checksum.
- Observed: 436 unique DepMap PatientID groups; 354 development models (349 groups) and 88 holdout models (87 groups). No shared group IDs. Five development folds have 71, 71, 71, 71 and 70 models. All 21 lineages in development, 17 in holdout: Ampulla of Vater, Bowel, Peripheral Nervous System and Thyroid absent from holdout.
- Limitation: the split is not lineage-stratified. PatientID describes a shared tissue sample, not necessarily a unique donor. Full-cohort aggregate AUC summaries were observed before splitting; the holdout is internal and partially characterized, though individual outcome values were not used to assign models. Reserve holdout labels for final evaluation and do not reroll the split.
- Outputs: [protocol](../config/cohort_v1.json), [split audit](../results/audit/split_v1.md), [aggregate JSON](../results/audit/split_v1.json); row-level local files under Git-ignored data/processed/cohort_v1/. No prediction model has been fitted.
- Next: development-only exploratory response analysis, then group-aware mean and lineage baselines with fixed CV folds.
