# E01 — Mean versus lineage-only prediction

Development-only 5-fold group-disjoint CV; no holdout labels were read. Each validation prediction uses only training-fold outcomes. The lineage model predicts the mean training AUC for that lineage; unseen lineages use the global training mean. No hyperparameters or molecular predictors were used.

## Pooled out-of-fold performance

| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---|---:|---:|---:|---:|
| primary | 354 | mean | 0.2033 | 0.1766 | -0.0088 | -0.1151 |
| primary | 354 | lineage | 0.1823 | 0.1459 | 0.1888 | 0.4091 |
| curve_r2_ge_0 | 313 | mean | 0.2058 | 0.1789 | -0.0088 | -0.1167 |
| curve_r2_ge_0 | 313 | lineage | 0.1871 | 0.1515 | 0.1666 | 0.4240 |
| curve_r2_ge_0.5 | 146 | mean | 0.1959 | 0.1623 | -0.0006 | -0.0297 |
| curve_r2_ge_0.5 | 146 | lineage | 0.2047 | 0.1600 | -0.0928 | 0.2194 |

## Primary comparison and conditional uncertainty

- RMSE improvement (mean minus lineage): 0.0210
- MAE improvement (mean minus lineage): 0.0307
- Unseen-lineage fallback predictions: 1/354
- RMSE improvement: 95% paired patient/sample-group bootstrap percentile interval [0.0088, 0.0335] (2,000 replicates).
- MAE improvement: 95% paired patient/sample-group bootstrap percentile interval [0.0209, 0.0407] (2,000 replicates).

Bootstrap intervals condition on fixed OOF predictions and do not capture training/refitting uncertainty or establish external generalization.

## Primary fold results

| Fold | Training N | Validation N | Mean RMSE | Lineage RMSE | Lineage fallback N |
|---:|---:|---:|---:|---:|---:|
| 0 | 283 | 71 | 0.1941 | 0.1710 | 0 |
| 1 | 283 | 71 | 0.1864 | 0.1883 | 0 |
| 2 | 283 | 71 | 0.2075 | 0.1721 | 0 |
| 3 | 283 | 71 | 0.2225 | 0.2029 | 0 |
| 4 | 284 | 70 | 0.2038 | 0.1748 | 1 |

## Interpretation and limitations

- Primary lineage RMSE is 10.3% lower than the global mean benchmark. This measures the contribution of lineage context under the fixed development folds, not causality or a clinical effect.

- Predictive R² uses pooled OOF labels as its denominator reference and is distinct from the dose-response curve-fit R². Spearman is undefined for constant predictions; pooled fold-specific mean predictions can vary solely because training means differ.
- Sensitivity cohorts refit both predictors on the prespecified curve-fit subsets, using the same fold assignments. Their outcome distributions and sample sizes differ, so do not compare metrics across cohorts as evidence that filtering improves prediction.
- These are internal development CV benchmarks, not final holdout performance. The split is not lineage-stratified; related models are grouped by shared tissue-sample IDs, not verified unique donors.
- Row-level OOF predictions are Git-ignored; use them locally for paired comparisons with molecular models. Next: gene expression within the same frozen folds.
