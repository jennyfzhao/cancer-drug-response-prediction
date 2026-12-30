# Step 14A — Final model and evaluation protocol lock

Primary model: **expression-only ridge**. Primary comparator: **lineage mean**. Primary metric: RMSE. No holdout profiles or labels loaded by this step.

Expression-only ridge is the primary model because expression plus targeted mutations reduced development RMSE by only 0.000308 and the conditional paired interval included zero. Secondary models are descriptive ablations, not a new holdout-based selection contest.

All previously evaluated model families are retained as secondary descriptive ablations. Choose final alpha using all five original development folds, pooled RMSE and a larger-alpha tie-break; these tuning scores are not unbiased model-performance estimates. During evaluation refit fixed-alpha models on the appropriate complete development subset before outcome access. No clipping, no holdout-based model selection.

## Final regularization parameters

| Model | Primary | Curve R² ≥0 | Curve R² ≥0.5 |
|---|---:|---:|---:|
| expression | 1000 | 1000 | 1000 |
| lineage_plus_expression | 1000 | 1000 | 1000 |
| modules | 100 | 100 | 1000 |
| lineage_plus_modules | 100 | 100 | 1000 |
| mutation | 10 | 10 | 100 |
| lineage_plus_mutation | 100 | 10 | 100 |
| expression_plus_mutation | 1000 | 1000 | 1000 |
| lineage_plus_expression_plus_mutation | 1000 | 1000 | 1000 |

Mean and lineage baselines have no hyperparameters.

## Locked evaluation rules

- Report RMSE, MAE, predictive R² and Spearman on the fixed 88-model internal holdout. Compare expression vs lineage as the primary result; secondary comparisons are descriptive.
- If mutation coverage is incomplete in holdout, evaluate mutation models on complete cases and recompute comparators on the identical cases, without changing training cohorts or the primary expression-only comparison.
- For prespecified curve-quality sensitivities refit using corresponding development subsets and evaluate the corresponding holdout subsets. The same held-out labels are not used for tuning.
- Use a paired patient/sample-group bootstrap (2,000 replicates, seed 42) of fixed prediction errors for RMSE and MAE improvement; conditional uncertainty does not capture full refitting or external validation.
- Output predictions before reading held-out labels. Report coverage, unseen-lineage fallback and out-of-range predictions. Keep row-level predictions local. Do not retune after opening the holdout.
- This internal holdout was partially characterized during aggregate feasibility QC before split creation. No external or unseen-lineage generalization is implied.

The JSON locks final alphas, source file checksums, prior report and code checksums. Step 14B requires an explicit evaluation command.
