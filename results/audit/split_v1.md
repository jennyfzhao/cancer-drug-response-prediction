# Frozen cohort and grouped split (v1)

No outcome values were used to allocate groups. Prior aggregate QC informed eligibility;
holdout data are reserved for final evaluation, not model or feature selection.

| Partition | Models | Patient/sample groups |
|---|---:|---:|
| cohort | 442 | 436 |
| development | 354 | 349 |
| holdout | 88 | 87 |
| Development CV fold 0 | 71 | 70 |
| Development CV fold 1 | 71 | 70 |
| Development CV fold 2 | 71 | 70 |
| Development CV fold 3 | 71 | 70 |
| Development CV fold 4 | 70 | 69 |

Patient/sample ID overlap: **0**.

## Lineage coverage

| Lineage | Development | Holdout |
|---|---:|---:|
| Ampulla of Vater | 1 | 0 |
| Biliary Tract | 2 | 4 |
| Bladder/Urinary Tract | 17 | 6 |
| Bone | 7 | 2 |
| Bowel | 25 | 0 |
| Breast | 19 | 2 |
| CNS/Brain | 26 | 6 |
| Esophagus/Stomach | 30 | 6 |
| Head and Neck | 18 | 4 |
| Kidney | 15 | 2 |
| Liver | 12 | 4 |
| Lung | 67 | 22 |
| Ovary/Fallopian Tube | 19 | 5 |
| Pancreas | 23 | 7 |
| Peripheral Nervous System | 5 | 0 |
| Pleura | 8 | 1 |
| Prostate | 3 | 1 |
| Skin | 27 | 9 |
| Soft Tissue | 4 | 3 |
| Thyroid | 9 | 0 |
| Uterus | 17 | 4 |

Absent from development: None
Absent from holdout: Ampulla of Vater, Bowel, Peripheral Nervous System, Thyroid

The split is not lineage-stratified. Do not reroll it based on outcome or coverage. A lineage-only baseline must handle unseen lineages using a development-fitted fallback.

Assignment SHA-256: `0c3fa456b997e1ddb35e16ab55675a69016c9f29d1cd82d33780294b0987c640`

Local (Git-ignored) files: data/processed/cohort_v1/{assignments,development,holdout}.csv.
Use development.csv only for EDA, feature selection, preprocessing and cross-validation.
Use curve R² only for prespecified sensitivity subsets, not as a predictor.
Technical reruns must not be treated as independent external validation.
