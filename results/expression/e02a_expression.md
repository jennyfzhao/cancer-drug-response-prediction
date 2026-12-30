# E02a — Ridge regression with basal gene expression

Development only: 354 models × 19,218 protein-coding genes. Missing expression entries: 0. Holdout labels and profiles were not used.

Top 1,000 variable genes (or fewer if insufficient eligible) selected within every training fold; ≥80% observed in training, median imputation and scaling fitted on training only. Expression-only ridge uses global training means. Lineage-plus-expression ridge removes training-lineage means from expression and response, fits residuals, and adds the lineage response mean back to predictions (global means for unseen lineages). This estimates incremental within-lineage expression signal with unpenalized lineage-specific intercepts. No prediction clipping.

Nested CV: five frozen outer development folds; remaining four serve as inner folds for pooled RMSE tuning of ridge alpha. Refit the selected alpha on the outer training fold only. Baselines match E01.

## Pooled outer out-of-fold performance

| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---|---:|---:|---:|---:|
| primary | 354 | mean | 0.2033 | 0.1766 | -0.0088 | -0.1151 |
| primary | 354 | lineage | 0.1823 | 0.1459 | 0.1888 | 0.4091 |
| primary | 354 | expression | 0.1558 | 0.1234 | 0.4073 | 0.6377 |
| primary | 354 | lineage_plus_expression | 0.1606 | 0.1272 | 0.3703 | 0.6029 |
| curve_r2_ge_0 | 313 | mean | 0.2058 | 0.1789 | -0.0088 | -0.1167 |
| curve_r2_ge_0 | 313 | lineage | 0.1871 | 0.1515 | 0.1666 | 0.4240 |
| curve_r2_ge_0 | 313 | expression | 0.1601 | 0.1277 | 0.3901 | 0.6313 |
| curve_r2_ge_0 | 313 | lineage_plus_expression | 0.1657 | 0.1322 | 0.3460 | 0.5967 |
| curve_r2_ge_0.5 | 146 | mean | 0.1959 | 0.1623 | -0.0006 | -0.0297 |
| curve_r2_ge_0.5 | 146 | lineage | 0.2047 | 0.1600 | -0.0928 | 0.2194 |
| curve_r2_ge_0.5 | 146 | expression | 0.1679 | 0.1418 | 0.2646 | 0.4919 |
| curve_r2_ge_0.5 | 146 | lineage_plus_expression | 0.1899 | 0.1536 | 0.0594 | 0.3691 |

## Increment over lineage baseline

- expression: RMSE improvement 0.0265; conditional paired group-bootstrap 95% interval [0.0174, 0.0361].
- lineage_plus_expression: RMSE improvement 0.0217; conditional paired group-bootstrap 95% interval [0.0141, 0.0298].

Positive improvement indicates lower error. Intervals resample fixed OOF errors (2,000 reps), not complete retraining uncertainty.

## Primary outer-fold tuning

| Fold | Selected genes | Expression alpha | Lineage + expression alpha | Expression RMSE | Lineage + expression RMSE |
|---:|---:|---:|---:|---:|---:|
| 0 | 1000 | 1000 | 1000 | 0.1420 | 0.1453 |
| 1 | 1000 | 1000 | 1000 | 0.1534 | 0.1666 |
| 2 | 1000 | 1000 | 1000 | 0.1566 | 0.1552 |
| 3 | 1000 | 1000 | 1000 | 0.1790 | 0.1802 |
| 4 | 1000 | 1000 | 1000 | 0.1450 | 0.1534 |

## Interpretation

Both molecular predictors reduce primary RMSE relative to the lineage-only baseline; the expression-only model has the lowest observed RMSE. The lineage-adjusted model beating lineage alone suggests additional within-lineage expression information, but the expression-only model may also learn tissue context. Do not claim that gene expression is independent of lineage or that it identifies causal biomarkers. The same direction of RMSE improvement over lineage is observed in the two prespecified curve-quality subsets.

## Limitations

High-dimensional RNA expression, limited models and lineage imbalance constrain inference. These are nested internal CV estimates, not holdout/external performance or causal biomarkers. Ridge coefficients are not mechanistic validation. Some unconstrained predictions can fall outside the observed AUC range; counts are in JSON. Curve-quality sensitivity cohorts use the same fold assignments but different training and validation populations. Local feature matrices and row-level predictions are Git-ignored.
