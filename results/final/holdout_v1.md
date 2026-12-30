# Step 14B — Locked internal holdout evaluation

Predictions were fixed before accessing holdout labels. Models, alphas and evaluation comparisons were locked in step 14A. No holdout tuning.

| Cohort | Model | N | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---|---:|---:|---:|---:|---:|
| primary | mean | 88 | 0.1984 | 0.1741 | -0.0033 | undefined |
| primary | lineage | 88 | 0.1840 | 0.1528 | 0.1370 | 0.3653 |
| primary | expression | 88 | 0.1506 | 0.1249 | 0.4218 | 0.6342 |
| primary | lineage_plus_expression | 88 | 0.1717 | 0.1387 | 0.2479 | 0.5443 |
| primary | modules | 88 | 0.1902 | 0.1647 | 0.0771 | 0.2925 |
| primary | lineage_plus_modules | 88 | 0.1756 | 0.1437 | 0.2135 | 0.4791 |
| primary | mutation | 88 | 0.1863 | 0.1535 | 0.1153 | 0.4087 |
| primary | lineage_plus_mutation | 88 | 0.1697 | 0.1386 | 0.2654 | 0.5196 |
| primary | expression_plus_mutation | 88 | 0.1498 | 0.1240 | 0.4279 | 0.6470 |
| primary | lineage_plus_expression_plus_mutation | 88 | 0.1701 | 0.1365 | 0.2624 | 0.5531 |
| curve_r2_ge_0 | mean | 75 | 0.2008 | 0.1757 | -0.0021 | undefined |
| curve_r2_ge_0 | lineage | 75 | 0.1917 | 0.1595 | 0.0859 | 0.3262 |
| curve_r2_ge_0 | expression | 75 | 0.1505 | 0.1228 | 0.4371 | 0.6592 |
| curve_r2_ge_0 | lineage_plus_expression | 75 | 0.1688 | 0.1355 | 0.2912 | 0.5365 |
| curve_r2_ge_0 | modules | 75 | 0.1924 | 0.1676 | 0.0792 | 0.2667 |
| curve_r2_ge_0 | lineage_plus_modules | 75 | 0.1808 | 0.1494 | 0.1869 | 0.4548 |
| curve_r2_ge_0 | mutation | 75 | 0.1954 | 0.1616 | 0.0511 | 0.3580 |
| curve_r2_ge_0 | lineage_plus_mutation | 75 | 0.1799 | 0.1488 | 0.1952 | 0.4670 |
| curve_r2_ge_0 | expression_plus_mutation | 75 | 0.1502 | 0.1222 | 0.4388 | 0.6563 |
| curve_r2_ge_0 | lineage_plus_expression_plus_mutation | 75 | 0.1680 | 0.1343 | 0.2985 | 0.5390 |
| curve_r2_ge_0.5 | mean | 33 | 0.1800 | 0.1489 | -0.0313 | undefined |
| curve_r2_ge_0.5 | lineage | 33 | 0.1850 | 0.1470 | -0.0890 | 0.3478 |
| curve_r2_ge_0.5 | expression | 33 | 0.1357 | 0.1021 | 0.4143 | 0.6946 |
| curve_r2_ge_0.5 | lineage_plus_expression | 33 | 0.1486 | 0.1123 | 0.2971 | 0.5549 |
| curve_r2_ge_0.5 | modules | 33 | 0.1787 | 0.1477 | -0.0168 | 0.2497 |
| curve_r2_ge_0.5 | lineage_plus_modules | 33 | 0.1833 | 0.1463 | -0.0690 | 0.3315 |
| curve_r2_ge_0.5 | mutation | 33 | 0.1721 | 0.1394 | 0.0569 | 0.3279 |
| curve_r2_ge_0.5 | lineage_plus_mutation | 33 | 0.1762 | 0.1405 | 0.0113 | 0.3322 |
| curve_r2_ge_0.5 | expression_plus_mutation | 33 | 0.1353 | 0.1019 | 0.4174 | 0.7210 |
| curve_r2_ge_0.5 | lineage_plus_expression_plus_mutation | 33 | 0.1482 | 0.1121 | 0.3007 | 0.5559 |

## Matched comparisons

### primary (n=88; mutation complete n=88; unseen-lineage fallback n=0)
- primary_expression_vs_lineage: RMSE improvement 0.0334; conditional paired 95% interval [0.0121, 0.0537] (n=88).
- lineage_plus_modules_vs_lineage: RMSE improvement 0.0083; conditional paired 95% interval [0.0005, 0.0174] (n=88).
- expression_plus_mutation_vs_expression: RMSE improvement 0.0008; conditional paired 95% interval [-0.0010, 0.0026] (n=88).
- lineage_plus_expression_plus_mutation_vs_lineage_plus_expression: RMSE improvement 0.0017; conditional paired 95% interval [0.0002, 0.0031] (n=88).

### curve_r2_ge_0 (n=75; mutation complete n=75; unseen-lineage fallback n=0)
- primary_expression_vs_lineage: RMSE improvement 0.0413; conditional paired 95% interval [0.0204, 0.0625] (n=75).
- lineage_plus_modules_vs_lineage: RMSE improvement 0.0109; conditional paired 95% interval [0.0028, 0.0189] (n=75).
- expression_plus_mutation_vs_expression: RMSE improvement 0.0002; conditional paired 95% interval [-0.0019, 0.0021] (n=75).
- lineage_plus_expression_plus_mutation_vs_lineage_plus_expression: RMSE improvement 0.0009; conditional paired 95% interval [-0.0009, 0.0024] (n=75).

### curve_r2_ge_0.5 (n=33; mutation complete n=33; unseen-lineage fallback n=0)
- primary_expression_vs_lineage: RMSE improvement 0.0493; conditional paired 95% interval [0.0184, 0.0833] (n=33).
- lineage_plus_modules_vs_lineage: RMSE improvement 0.0017; conditional paired 95% interval [-0.0019, 0.0054] (n=33).
- expression_plus_mutation_vs_expression: RMSE improvement 0.0004; conditional paired 95% interval [-0.0007, 0.0013] (n=33).
- lineage_plus_expression_plus_mutation_vs_lineage_plus_expression: RMSE improvement 0.0004; conditional paired 95% interval [-0.0011, 0.0019] (n=33).

## Limitations

Internal holdout, previously characterized through aggregate QC; no external validation or causal conclusions. Secondary comparisons are descriptive. Fixed-prediction bootstrap intervals condition on trained predictions; no model refitting uncertainty. Predictions outside the observed AUC range were not clipped. Mutation-matched comparator metrics and out-of-range counts are in JSON.
