# Experimental design

## Biological hypothesis

MAPK pathway state and PI3K–AKT–mTOR-associated transcriptional programs may explain some MEK inhibitor response variability beyond lineage and canonical oncogenic mutations. Predictive associations do not establish causal signaling or therapeutic efficacy.

```mermaid
flowchart TD
 RTK[Receptor tyrosine kinase] --> RAS[RAS]
 RAS --> RAF[RAF]
 RAF --> MEK[MEK]
 MEK --> ERK[ERK]
 ERK --> P[Proliferation]
 RTK --> PI3K[PI3K]
 PI3K --> AKT[AKT]
 AKT --> MTOR[mTOR]
 MTOR --> S[Growth / survival]
 RAS -. context-dependent signaling .-> PI3K
 Drug[Trametinib] -- inhibits --> MEK
```

Simplified conceptual diagram, not a comprehensive or experimentally established network in the study cohort.

## Phase 0: feasibility

- Primary endpoint candidate: finite fitted PRISM AUC; confirm assay definition and direction from the source README.
- Join via DepMap model IDs; select one representative basal expression profile per model using release documentation.
- Check compound identity, screen IDs, replicate or duplicate curves, expression availability, lineage distribution, missing outcomes and fit quality.
- Do not inspect held-out outcomes for feature decisions. Decide eligibility, split strategy and duplicate handling before fitting.
- If coverage is poor, evaluate a revised drug/screen and document why.

## Planned experiments

| ID | Comparison | Rationale |
|---|---|---|
| E01 | Mean predictor vs lineage-only | Quantify tissue context |
| E02 | Mutations vs expression vs both | Evaluate molecular information beyond baseline |
| E03 | Pathway signatures vs gene-level models | Compare interpretability and held-out performance |
| E04 | Elastic Net vs Random Forest/XGBoost | Evaluate nonlinear relationships with matched splits |
| E05 | Held-out lineages / separate GDSC screen | Test transferability |

Use group-aware splitting if repeated observations per model or linked patient; fit preprocessing, feature selection and tuning only in training folds. Report uncertainty and held-out RMSE/MAE/R²/Spearman. Examine cohort overlap and endpoint comparability across screens. Report limitations from tissue composition and in vitro assays.


## Frozen primary protocol (v1, step 9)

- Outcome: continuous fitted trametinib dose-response AUC from PRISM secondary MTS010, not binary responder status or clinical outcome. PRISM describes fitting viability data; lower fitted viability AUC is interpreted as greater in-vitro sensitivity over the assayed range. The release README does not specify the exact AUC integration/normalization convention, so avoid unsupported numerical interpretations.
- Eligibility: the documented phase 0 checks (finite AUC, valid ACH identifier, passed STR, unique default expression profile, annotated cancer cell-line disease/lineage/DepMap type, no annotated engineering). No primary curve R² cutoff; empty engineering annotations do not prove lack of modification. Keep four cancer-annotated custom DepMap types without OncoTree code.
- Sensitivity analyses: refit and evaluate on subsets with curve R² ≥ 0 and ≥ 0.5, using the existing group assignments and reporting retained counts. These thresholds were selected for descriptive QC sensitivity before predictive modeling, not from performance. Curve-fit R² is never a predictor.
- Grouping: use DepMap PatientID (documented as a shared tissue-sample identifier), not a guarantee of independent donors. All models sharing an ID remain together. Fail on missing IDs rather than assume independence.
- Split: fixed 20% of patient/sample groups ordered by seeded SHA-256 (seed label 42) form holdout. No outcome or lineage values are used for group allocation. The remaining groups are allocated in descending group size, with seeded hash tie-breaks, to the smallest of five CV folds. Use the exact assigned folds across models; do not redraw them for performance. This split is not stratified by lineage.
- Development: conduct EDA on development data only; fit scaling, imputation, pathway transformations requiring learned statistics, feature selection and tuning within each training fold. Compare mean and lineage baselines with molecular models in the same folds. For unseen lineages, use the corresponding training-fold mean as the lineage baseline fallback. If reporting tuned CV estimates, label them as model-selection estimates rather than unbiased independent performance.
- Final evaluation: freeze feature definitions, hyperparameters and code before evaluating the holdout once for the prespecified comparisons; report RMSE, MAE, predictive R² and Spearman. Retrain each chosen pipeline on all development data. Report holdout lineage coverage and note that aggregate feasibility/QC summaries had already examined all candidate outcomes before split assignment, so this is an internal, partially characterized holdout, not a prospectively untouched or external validation cohort.
- Later transfer tests: explicitly separate held-out-lineage evaluation and external GDSC validation from internal holdout performance. HTS002 is a paired technical sensitivity analysis, not independent validation.

See [versioned protocol](../config/cohort_v1.json) and [split report](../results/audit/split_v1.md). Any change to eligibility, split assignment or outcome definition after v1 requires a new version and explanation; do not silently overwrite the frozen split.
