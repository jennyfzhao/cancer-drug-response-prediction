# Experimental design (preliminary)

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
