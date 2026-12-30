# E03b — Matched mutation and transcriptomic regression

Development only: 354 models, unique matching default DNA sequencing profile in both matrices, 40 mapped category-specific binary features. No holdout profiles or labels used.

| Matrix | Source genes | Mapped panel genes | Absent panel genes | Covered development models |
|---|---:|---:|---:|---:|
| Hotspot | 165 | 14 | 14 | 354 |
| Damaging | 19732 | 26 | 2 | 354 |

Collapse 1/2 to presence (not zygosity), 0 indicates no called mutation of the specified category in the supplied matrix. Missing columns are omitted, not imputed as mutation-negative. All mapped panel calls complete. Source file hashes and full genotype counts in JSON.

Restrict mutations to the fixed E03a panel; separate hotspot and LikelyLoF categories. Within each training fold require ≥3 positives and ≥3 negatives per feature; choose up to 1,000 expression genes by training variance using the E02a rules. Standardize each feature in the corresponding training data. Reuse the same five outer/four inner group-disjoint folds and alpha grid. Lineage-adjusted models use training-lineage centering. No clipping.

## Pooled out-of-fold metrics

| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---|---:|---:|---:|---:|
| primary | 354 | mean | 0.2033 | 0.1766 | -0.0088 | -0.1151 |
| primary | 354 | lineage | 0.1823 | 0.1459 | 0.1888 | 0.4091 |
| primary | 354 | mutation | 0.1851 | 0.1562 | 0.1630 | 0.3735 |
| primary | 354 | lineage_plus_mutation | 0.1852 | 0.1470 | 0.1625 | 0.4257 |
| primary | 354 | expression_plus_mutation | 0.1555 | 0.1231 | 0.4096 | 0.6360 |
| primary | 354 | lineage_plus_expression_plus_mutation | 0.1605 | 0.1271 | 0.3707 | 0.6007 |
| primary | 354 | expression_E02a | 0.1558 | 0.1234 | 0.4073 | 0.6377 |
| primary | 354 | lineage_plus_expression_E02a | 0.1606 | 0.1272 | 0.3703 | 0.6029 |
| curve_r2_ge_0 | 313 | mean | 0.2058 | 0.1789 | -0.0088 | -0.1167 |
| curve_r2_ge_0 | 313 | lineage | 0.1871 | 0.1515 | 0.1666 | 0.4240 |
| curve_r2_ge_0 | 313 | mutation | 0.1862 | 0.1586 | 0.1745 | 0.4054 |
| curve_r2_ge_0 | 313 | lineage_plus_mutation | 0.1844 | 0.1478 | 0.1908 | 0.4643 |
| curve_r2_ge_0 | 313 | expression_plus_mutation | 0.1597 | 0.1274 | 0.3929 | 0.6321 |
| curve_r2_ge_0 | 313 | lineage_plus_expression_plus_mutation | 0.1657 | 0.1322 | 0.3464 | 0.5963 |
| curve_r2_ge_0 | 313 | expression_E02a | 0.1601 | 0.1277 | 0.3901 | 0.6313 |
| curve_r2_ge_0 | 313 | lineage_plus_expression_E02a | 0.1657 | 0.1322 | 0.3460 | 0.5967 |
| curve_r2_ge_0.5 | 146 | mean | 0.1959 | 0.1623 | -0.0006 | -0.0297 |
| curve_r2_ge_0.5 | 146 | lineage | 0.2047 | 0.1600 | -0.0928 | 0.2194 |
| curve_r2_ge_0.5 | 146 | mutation | 0.1922 | 0.1602 | 0.0371 | 0.3042 |
| curve_r2_ge_0.5 | 146 | lineage_plus_mutation | 0.2029 | 0.1603 | -0.0731 | 0.2608 |
| curve_r2_ge_0.5 | 146 | expression_plus_mutation | 0.1684 | 0.1409 | 0.2609 | 0.4889 |
| curve_r2_ge_0.5 | 146 | lineage_plus_expression_plus_mutation | 0.1914 | 0.1553 | 0.0451 | 0.3698 |
| curve_r2_ge_0.5 | 146 | expression_E02a | 0.1679 | 0.1418 | 0.2646 | 0.4919 |
| curve_r2_ge_0.5 | 146 | lineage_plus_expression_E02a | 0.1899 | 0.1536 | 0.0594 | 0.3691 |

## Increment over matched E02a expression models

- expression_plus_mutation: RMSE improvement 0.0003, conditional paired group-bootstrap interval [-0.0003, 0.0009].
- lineage_plus_expression_plus_mutation: RMSE improvement 0.0000, conditional paired group-bootstrap interval [-0.0006, 0.0006].

## Interpretation

Mutation-only improves on the global mean but not the lineage-only baseline in the primary cohort. The expression-plus-mutation model has only a very small RMSE improvement over expression alone, and the paired interval includes zero; its Spearman correlation is slightly lower. Adding the targeted mutations does not establish a meaningful predictive gain over transcriptomics in this experiment. The stricter curve-quality subset slightly favors expression alone.

## Limitations

This is a targeted panel analysis rather than comprehensive mutation profiling. Binary calls lose allele-fraction information, do not capture copy-number changes, and do not establish functional activation or loss. DNA profile metadata verifies identifiers, not per-locus callability. Mutation prevalence is sparse; equal regularization per standardized feature may favor the much larger expression block. Nested development CV and fixed-OOF bootstrap intervals are internal evidence only; no holdout/external conclusions.
