# Cohort eligibility and curve-quality audit

Candidate cohort only; no model has been trained and no fit cutoff has been selected.

- Screen: MTS010
- Screen-eligible models: 445
- Candidate models after metadata/expression checks: 442
- Missing curve R²: 0
- Patient IDs with multiple models: 6
- Models without patient IDs: 0

## Exclusions (first applicable reason)

- missing or nonunique default expression: 2
- non cancerous: 1

## Candidate models without OncoTree code

- Rhabdoid Cancer: 2
- SMARCA4-deficient undifferentiated tumor: 2

DepMap permits custom model-type codes. These models have explicit disease, lineage and DepMap type annotations and remain provisional candidates.

## Fitted response distributions

| Metric | N | Minimum | Q1 | Median | Q3 | Maximum |
|---|---:|---:|---:|---:|---:|---:|
| auc | 442 | 0.293 | 0.655 | 0.864 | 1.000 | 1.000 |
| curve_r2 | 442 | -0.441 | 0.094 | 0.386 | 0.645 | 0.973 |

## Illustrative fit-quality thresholds

| Minimum curve R² | Retained | Percent | Lineages | Median AUC |
|---:|---:|---:|---:|---:|
| 0.00 | 388 | 87.8% | 21 | 0.830 |
| 0.25 | 272 | 61.5% | 21 | 0.710 |
| 0.50 | 179 | 40.5% | 21 | 0.635 |
| 0.75 | 68 | 15.4% | 15 | 0.526 |

Curve R² describes dose-response fit, not predictive model performance. A low R² may reflect noisy or flat response curves; the supplied table has no convergence column despite the README documenting one. No hard cutoff is justified by this audit alone. Thresholds are exploratory, not tuned for predictive accuracy.

Candidate eligibility assumes a unique default expression profile, a clearly annotated cancer cell line, and no annotated engineering. Empty engineering fields are treated as not annotated, not proof the model is unmodified. See JSON for lineage retention by threshold. Only aggregate outputs are generated.
