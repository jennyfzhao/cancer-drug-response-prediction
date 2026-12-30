# Development-only exploratory response analysis

Screen: MTS010. Endpoint: fitted trametinib viability AUC. Only development outcomes were analyzed. Individual model values are not exported; no holdout labels were read.

- Models: 354 (349 patient/sample groups)
- AUC median: 0.864; IQR: 0.653–1.000
- AUC ≥0.95: 141/354 (39.8%)
- AUC exactly 1: 128/354
- Spearman correlation, fitted AUC vs curve-fit R²: -0.637

## Lineage summaries

| Lineage | N | Q1 | Median | Q3 |
|---|---:|---:|---:|---:|
| Skin | 27 | 0.412 | 0.549 | 0.701 |
| Head and Neck | 18 | 0.562 | 0.627 | 0.734 |
| Bowel | 25 | 0.465 | 0.645 | 0.879 |
| Pancreas | 23 | 0.596 | 0.695 | 0.840 |
| Bladder/Urinary Tract | 17 | 0.552 | 0.750 | 0.891 |
| Liver | 12 | 0.691 | 0.840 | 1.000 |
| Kidney | 15 | 0.802 | 0.855 | 1.000 |
| Esophagus/Stomach | 30 | 0.724 | 0.861 | 0.997 |
| Lung | 67 | 0.733 | 0.865 | 1.000 |
| Peripheral Nervous System | 5 | 0.594 | 0.881 | 1.000 |
| Thyroid | 9 | 0.866 | 0.928 | 1.000 |
| Ovary/Fallopian Tube | 19 | 0.859 | 0.987 | 1.000 |
| Bone | 7 | 1.000 | 1.000 | 1.000 |
| Breast | 19 | 1.000 | 1.000 | 1.000 |
| CNS/Brain | 26 | 0.935 | 1.000 | 1.000 |
| Pleura | 8 | 1.000 | 1.000 | 1.000 |
| Uterus | 17 | 0.975 | 1.000 | 1.000 |
| Ampulla of Vater | 1 | — | — | — |
| Biliary Tract | 2 | — | — | — |
| Prostate | 3 | — | — | — |
| Soft Tissue | 4 | — | — | — |

AUC summaries for lineages with fewer than five models are suppressed; all models remain in the analysis cohort.

## Response by curve-fit quality

| Curve R² stratum | N | Q1 | Median | Q3 |
|---|---:|---:|---:|---:|
| < 0 | 41 | 0.957 | 1.000 | 1.000 |
| 0–<0.25 | 94 | 0.911 | 1.000 | 1.000 |
| 0.25–<0.50 | 73 | 0.713 | 0.841 | 1.000 |
| 0.50–<0.75 | 91 | 0.593 | 0.707 | 0.873 |
| ≥ 0.75 | 55 | 0.424 | 0.518 | 0.686 |

## Figures

![AUC distribution](../figures/eda_auc_distribution.png)

![Lineage response medians and IQRs](../figures/eda_lineage_response.png)

![Response by curve-fit quality](../figures/eda_curve_quality_response.png)

## Interpretation

AUC is a continuous fitted in-vitro response endpoint, not a clinical outcome. Lower AUC is interpreted as greater sensitivity over the assayed range. Values near 1 are concentrated at the upper end of the observed range; this is not a validated binary response cutoff.

Lineage summaries describe the observed development models, not causal effects or estimates of patient response. Sample sizes and shared tissue-sample groups limit inference. Curve-fit R² is a quality descriptor, not predictive R²; association with AUC motivates the frozen sensitivity analyses, not exclusion or adding fit quality as a predictor.

Next: evaluate the development-fold mean and lineage baselines. Keep the existing holdout closed.
