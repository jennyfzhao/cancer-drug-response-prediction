# E03a — Core signaling-component expression modules

Development only: 354 models, 28 uniquely mapped genes, 5 modules. Missing panel entries: 0. No holdout profiles or labels used.

The gene panel is a manually defined, Reactome-informed set of core signaling components fixed before this experiment; it is not a complete Reactome pathway gene set or a validated activity signature. Each score is the mean of gene expression z-scores computed with training-fold means and standard deviations. Regulatory and effector modules are separate; no sign is imposed. Ridge uses the same nested group CV and alpha grid as E02a. Lineage-adjusted modules use training-lineage centering, not penalized one-hot lineage indicators.

## Module definitions

| Module | Mapped gene symbols |
|---|---|
| RAS_RAF | KRAS, NRAS, HRAS, ARAF, BRAF, RAF1 |
| MEK_ERK | MAP2K1, MAP2K2, MAPK1, MAPK3 |
| PI3K_AKT | PIK3CA, PIK3CB, PIK3CD, PIK3R1, PIK3R2, PIK3R3, AKT1, AKT2, AKT3 |
| MTOR_C1_EFFECTORS | MTOR, RPTOR, RHEB, MLST8, RPS6KB1, EIF4EBP1 |
| PI3K_MTOR_NEGATIVE_REGULATORS | PTEN, TSC1, TSC2 |

## Pooled outer out-of-fold metrics

| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---|---:|---:|---:|---:|
| primary | 354 | mean | 0.2033 | 0.1766 | -0.0088 | -0.1151 |
| primary | 354 | lineage | 0.1823 | 0.1459 | 0.1888 | 0.4091 |
| primary | 354 | modules | 0.1976 | 0.1666 | 0.0468 | 0.2481 |
| primary | 354 | lineage_plus_modules | 0.1779 | 0.1398 | 0.2275 | 0.4743 |
| primary | 354 | expression_E02a | 0.1558 | 0.1234 | 0.4073 | 0.6377 |
| curve_r2_ge_0 | 313 | mean | 0.2058 | 0.1789 | -0.0088 | -0.1167 |
| curve_r2_ge_0 | 313 | lineage | 0.1871 | 0.1515 | 0.1666 | 0.4240 |
| curve_r2_ge_0 | 313 | modules | 0.2001 | 0.1690 | 0.0467 | 0.2627 |
| curve_r2_ge_0 | 313 | lineage_plus_modules | 0.1827 | 0.1453 | 0.2054 | 0.4762 |
| curve_r2_ge_0 | 313 | expression_E02a | 0.1601 | 0.1277 | 0.3901 | 0.6313 |
| curve_r2_ge_0.5 | 146 | mean | 0.1959 | 0.1623 | -0.0006 | -0.0297 |
| curve_r2_ge_0.5 | 146 | lineage | 0.2047 | 0.1600 | -0.0928 | 0.2194 |
| curve_r2_ge_0.5 | 146 | modules | 0.1964 | 0.1630 | -0.0057 | -0.0134 |
| curve_r2_ge_0.5 | 146 | lineage_plus_modules | 0.2045 | 0.1596 | -0.0904 | 0.2363 |
| curve_r2_ge_0.5 | 146 | expression_E02a | 0.1679 | 0.1418 | 0.2646 | 0.4919 |

## Increment compared with lineage alone

- modules: RMSE improvement -0.0153; conditional paired group-bootstrap 95% interval [-0.0287, -0.0023].
- lineage_plus_modules: RMSE improvement 0.0044; conditional paired group-bootstrap 95% interval [0.0003, 0.0087].

## Interpretation

The lineage-plus-modules model has a modestly lower primary RMSE than lineage alone; the modules-only model is weaker. The wider E02a gene-expression model has the lowest RMSE. On the stricter curve-fit subset the module increment over lineage is negligible. A compact, hand-defined representation trades predictive information for a simpler biological interpretation; these results motivate testing mutation information without claiming the module scores are measurements of pathway activation.

## Limitations

Core component mRNA abundance does not measure protein phosphorylation, mutation state or signaling activity. These hand-defined low-dimensional modules are a simplified biologically motivated comparator, not a replacement for published signatures. Foldwise training-only scaling prevents feature leakage. Negative regulators are not interpreted as pathway activation. Performance is nested internal development CV; fixed-OOF bootstrap intervals do not capture complete retraining uncertainty. Mutation features are pending the version-matched genotyped matrices.

## References

- [Reactome RAF/MAP kinase cascade](https://reactome.org/content/detail/R-HSA-5673001) (R-HSA-5673001)
- [Reactome RAF activation](https://reactome.org/content/detail/R-HSA-5673000) (R-HSA-5673000)
- [Reactome PI3K/AKT Signaling in Cancer](https://reactome.org/content/detail/R-HSA-2219528) (R-HSA-2219528)
- [Reactome MTOR signalling](https://reactome.org/content/detail/R-HSA-165159) (R-HSA-165159)
