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


## E02a expression protocol (step 12)

- Versioned configuration: [e02_expression.json](../config/e02_expression.json). Use basal protein-coding log-transformed TPM and the default representative profile. Exact ModelID join to the frozen development roster; no holdout profiles or outcomes loaded for E02a.
- Primary features: choose up to 1,000 highest variance genes with at least 80% observed values and positive variance within each training fold. Impute missing selected-gene values using training medians and standardize using training statistics; no second logarithmic transformation. Deterministic column order breaks variance ties. Do not select genes globally or by validation response.
- Expression-only ridge: center expression and response by global training means, scale centered expression, fit L2-regularized regression without an additional intercept and add the mean response back.
- Lineage-adjusted expression ridge: center expression and response within training lineage and scale the centered expression, then fit ridge residuals; add the corresponding training lineage mean back. This uses unpenalized lineage-specific intercepts for seen lineages, global training means for unseen lineages. It differs from including penalized one-hot lineage indicators.
- Nested tuning: for each frozen outer development fold, use the four remaining folds for inner tuning of alpha ∈ {0.1, 1, 10, 100, 1000, 10000}; select minimum pooled inner RMSE (larger alpha breaks ties). Refit all preprocessing and the model on the full outer training set. No clipping. Pool exactly one prediction per outer-validation model. Prespecified sensitivity subsets use the same nested assignments.
- Compare the identical global and lineage mean baselines from E01; validate their metrics against the previous report. Conditional paired group bootstrap provides uncertainty around fixed OOF RMSE/MAE differences; no claim to full refitting uncertainty. Record selected alpha, fold metrics and retained features per fold; no holdout evaluation until the final protocol is locked.


## E03a core signaling module protocol (step 13A)

- [Configuration](../config/e03a_pathway_modules.json) defines a manually selected set of 28 core-component genes grouped into five modules, informed by Reactome RAF/MAP kinase cascade, RAF activation, PI3K/AKT Signaling in Cancer and MTOR signalling (stable pathway IDs and URLs recorded). This is an original study panel, not a downloaded exhaustive gene set or validated activation signature.
- Match exact gene symbols to unique DepMap Entrez-labeled columns, fail on ambiguous/missing genes, and verify the expression source hash. Use only development data. For every inner and outer training split, compute per-gene training mean and standard deviation after training-only median imputation; a constant training gene contributes zero. Average z-scores in each fixed module. Separate negative regulator abundance rather than presume its direction reflects activity.
- Use five module scores as predictors in ridge and lineage-adjusted ridge (training-lineage centered module features and response with global fallback for unseen lineages). Reuse the E02a alpha grid, nested fixed grouped folds, pooled metrics, curve-fit sensitivity subsets and conditional bootstrap. The shared evaluator accepts a feature-preparation callback; E02a defaults are unchanged.
- Compare E01 and E02a outcomes on the exact same development subsets. Do not claim pathway activation, phosphoprotein changes, mutation effects or causal mechanisms from basal RNA module averages. External and holdout evaluation remain pending.
- Mutation features require the version-matched hotspot/damaging matrices; do not infer wild type from absent ungenotyped rows or missing calls. Audit the actual file headers and metadata before deciding coverage.


## E03b targeted mutation protocol (step 13B)

- Use the genotyped 26Q3 hotspot and damaging matrices, linking the unique default ModelID/SequencingID/ModelConditionID with WGS/WES profile metadata. Check both matrices use identical sequencing IDs for a model. Match exact symbol and Entrez-labeled column to the fixed E03a panel, omitting absent categories rather than imputing them as nonmutation. Record all matrix code counts among development rows and raw SHA-256 hashes. Unknown Entrez columns outside the panel are counted but not used.
- Collapse documented codes 1 and 2 into mutation presence, separating hotspot and LikelyLoF damaging calls. Zero denotes absence of the called category in that matrix, not absence of every variant or confirmed per-locus coverage. Missing panel calls or profiles require an explicit matched-cohort protocol; E03b verifies all 354 development models are covered.
- Within every inner/outer training fold retain mutation features with at least three positive and three negative cases; use E02a training-only expression selection and imputation. Scale both blocks per feature, not per block. Fit mutation-only, lineage-adjusted mutation, expression-plus-mutation and lineage-adjusted combined ridge models using the same nested folds/alpha grid. Genomic features are targeted to the E03a panel, not all somatic alterations.
- Compare with matched E01/E02a predictions on the same rows and report paired fixed-OOF group-bootstrap uncertainty for increments over expression-only and lineage-adjusted expression. Verify E02a OOF identifiers, labels and RMSE before paired comparison. Continue both prespecified curve-fit subsets. Holdout data remain reserved.


## Step 14A: model selection and final internal evaluation lock

- Primary model/family selected using development evidence only: expression-only ridge. Primary comparator: lineage mean. Primary endpoint: fitted trametinib AUC; primary metric: RMSE (MAE, predictive R² and Spearman secondary). The near-zero mutation increment and uncertainty spanning zero favor the simpler model. Evaluate previously developed model families as descriptive secondary ablations, not holdout-based model selection.
- [Configuration](../config/final_evaluation_v1.json) and [lock](../results/final/final_protocol_v1.json) define the final alpha for each model and each prespecified development curve-quality subset using the same five frozen folds; choose minimum pooled CV RMSE, larger alpha on ties. Do not report these tuning scores as independent evaluation estimates. Refit fixed-alpha pipelines on the corresponding development subset and predict the holdout before accessing outcomes.
- The primary comparison uses the complete frozen holdout. If genotype profiles/calls are incomplete, restrict mutation comparisons to covered cases and compute all corresponding comparators on the identical holdout cases while preserving the complete development training cohort. Neither missing mutation calls nor absent categories become zeros.
- Apply the already fixed curve R² ≥0 and ≥0.5 filters only for sensitivity evaluations; predict all held-out profiles using models fitted to the appropriate development subsets before filtering held-out outcome/quality metadata. Do not treat between-subset RMSE changes as comparable population performance.
- Report conditional paired patient/sample-group bootstrap RMSE/MAE improvement intervals, 2,000 replicates, seed 42; prediction out-of-range counts, coverage and unseen-lineage fallback counts. Secondary comparisons descriptive; no multiplicity-based causal claims. No prediction clipping, post-holdout tuning or rerolling.
- Source and code checksums lock the evaluator and existing preprocessing functions. The evaluator requires explicit authorization flag, persists predictions locally before reading labels, verifies the original fitted labels against the frozen response source, and marks the holdout access so accidental repeat runs fail. Actual holdout evaluation has not been performed at this lock stage. The full-cohort feasibility/QC aggregates predate the split; call it an internal partially characterized holdout rather than prospectively untouched external validation.
- Scope decision: defer nonlinear models (E04) and leave-one-lineage/external transfer testing (E05) to a future protocol; avoid expanding the modeling search after locking this ridge-based study.
