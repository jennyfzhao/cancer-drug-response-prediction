# Trametinib screen comparison

Aggregate audit; not a final modeling cohort.

| Metric | HTS002 | MTS010 |
|---|---:|---:|
| drug rows | 474 | 449 |
| excluded missing ACH failed STR or nonfinite | 8 | 4 |
| unique STR pass finite models | 466 | 445 |
| with expression and metadata | 464 | 443 |
| patients with multiple models | 7 | 6 |
| Median AUC | 0.731 | 0.864 |
| Median R2 | 0.492 | 0.387 |

Paired models: 433; Spearman correlation: 0.790; median absolute AUC difference: 0.116.

## Preferred screen lineage coverage

| Lineage | Models |
|---|---:|
| Lung | 89 |
| Skin | 36 |
| Esophagus/Stomach | 36 |
| CNS/Brain | 32 |
| Pancreas | 30 |
| Bowel | 25 |
| Ovary/Fallopian Tube | 24 |
| Bladder/Urinary Tract | 23 |
| Head and Neck | 22 |
| Uterus | 21 |
| Breast | 21 |
| Kidney | 17 |
| Liver | 16 |
| Thyroid | 9 |
| Bone | 9 |
| Pleura | 9 |
| Soft Tissue | 7 |
| Biliary Tract | 6 |
| Peripheral Nervous System | 5 |
| Prostate | 4 |
| Ampulla of Vater | 1 |
| Fibroblast | 1 |

The source README recommends MTS010 when available. A single-screen primary cohort avoids combining batches. Consider HTS002 as a paired technical sensitivity analysis rather than independent validation. Investigate fit quality and lineage representation before a final cohort is frozen.
