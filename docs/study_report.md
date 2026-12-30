# Pathway-informed prediction of cancer drug response

**Author:** Jenny Zhao  
**Status:** Completed study narrative; archived at portfolio finalization.

For navigation and current reproduction instructions, see the [project overview](../README.md) and [reproduction guide](reproduce.md). Historical section headings and step decisions are retained for provenance.

## Research question
Can basal gene expression, oncogenic alterations and pathway-level features explain variation in cancer cell-line sensitivity to MEK inhibition beyond tissue of origin?

The initial compound is **trametinib**. MAPK and PI3K–AKT–mTOR are the prespecified pathways of interest. Feasibility, cohort QC, baseline prediction and nested transcriptomic regression are complete; core expression modules and targeted mutation models are also evaluated; the locked internal holdout evaluation is also complete.

## Workflow

```mermaid
flowchart TD
 A["DepMap 26Q3: model metadata + expression"] --> D["Audit model identifiers and overlap"]
 B["PRISM 19Q4: fitted dose response"] --> D
 D --> E{"Adequate coverage?"}
 E -->|Yes| F["Profile response by lineage"]
 E -->|No| G["Revise cohort or screen; log decision"]
 F --> H["Baseline and molecular feature ablations"]
 H --> I["Pathway and mutation feature ablations"]
 I --> J["Lock final models and evaluate internal holdout"]
 J --> K["Interpretation and limitations"]
```

## Research roadmap

| Phase | Question | Status |
|---|---|---|
| 0 | Do the inputs provide sufficient overlapping models? | Complete |
| 1 | How does response vary by lineage? | Complete |
| 2 | Do mutation and expression features improve a baseline? | Complete |
| 3 | Do pathway features explain additional variability? | Complete |
| 4 | Are nonlinear/interacting features useful? | Deferred to future work |
| 5 | How well do the locked models predict the internal holdout? | Complete; external transfer deferred |

## Reproduce phase 0

See [data acquisition](../data/README.md), [experimental design](../docs/experimental_design.md), and [research log](../docs/research_log.md). From the repository root, after downloading the three required CSV files:

```bash
python3 -m unittest discover -s tests
python3 src/audit_inputs.py
```

The script writes a file manifest and an aggregate feasibility report to `results/audit/`. It does not train a model or resolve duplicate curves automatically. Before publishing outputs, review the data provider's terms of use.

Raw input files, model weights and processed matrices are excluded from Git. No clinical predictions are intended: the outcome measures in vitro cell-line response, not patient outcomes.

Synthetic-data checks also run in GitHub Actions on pushes and pull requests. They require no restricted datasets.

## Phase 0 findings (preliminary)

```mermaid
flowchart TD
 A["923 trametinib response rows"] --> B["478 distinct models with finite AUC and ACH ID"]
 B --> C["476 with metadata and default expression"]
 B --> D["433 models measured in both screens"]
 D --> E["MTS010: provider-recommended technical redo"]
 E --> F["443 STR-passing models with metadata and default expression"]
 F --> G["Cancer-model QC: 442 models"]
 G --> H["Frozen patient-grouped splits: 354 development + 88 holdout"]
```

The recommended redo had sufficient preliminary coverage; the primary cohort is now frozen in step 9. See [feasibility](../results/audit/feasibility.md), [screen comparison](../results/audit/screen_comparison.md), and the [research log](../docs/research_log.md). Reproduce both audits with:

```bash
python3 src/audit_inputs.py
python3 src/audit_screens.py
```

## Candidate-cohort quality audit (step 8)

```bash
python3 -m unittest discover -s tests
python3 src/audit_cohort.py
```

[QC report](../results/audit/cohort_qc.md) | [Aggregate JSON](../results/audit/cohort_qc.json)

Of 445 MTS010 screen-eligible models, 442 remain after requiring a unique default expression profile, excluding explicitly non-cancerous or non-cell-line models, and checking disease, lineage, model-type and engineering annotations. Four cancer-annotated models use custom DepMap model types without OncoTree codes and remain provisional candidates. No curve-fit cutoff is imposed: requiring curve R² ≥ 0.5 would retain only 179/442 models and materially shift the fitted AUC distribution (median 0.864 to 0.635). Step 9 freezes eligibility and the grouped evaluation protocol; response profiling will use development data only. This is exploratory QC, not predictive performance.


## Frozen cohort and evaluation (step 9)

```bash
python3 -m unittest discover -s tests
python3 src/freeze_cohort.py
```

[Protocol](../config/cohort_v1.json) | [Split report](../results/audit/split_v1.md) | [Design](../docs/experimental_design.md)

The primary cohort includes 442 cancer cell lines (436 DepMap patient/sample groups), with no minimum curve-fit R². The fixed, outcome-blind, approximately 80/20 group split contains **354 development models (349 groups)** and **88 holdout models (87 groups)** with zero shared group identifiers. Development uses five fixed group-disjoint CV folds for model selection. The holdout is reserved for evaluation after training choices are finalized. All 21 lineages appear in development; four are absent from the holdout. The fixed split is not lineage-stratified, so performance is not representative of every lineage.

The script verifies raw-file hashes against the feasibility manifest and verifies the frozen assignment checksum on repeat runs. Row-level assignments and labels are generated locally under the Git-ignored `data/processed/cohort_v1/`. Reproduce the assignment from the versioned inputs and protocol, not from an uploaded row-level dataset.


## Exploratory response analysis (step 10)

[Development-only EDA report](../results/eda/development_response.md) | [Aggregate data](../results/eda/development_response.json)

Development set only (354 models). Median fitted AUC was 0.864 (IQR 0.653–1.000); 128/354 models had AUC exactly 1. The pronounced upper-end concentration argues for keeping a continuous endpoint and tracking errors across the response range, rather than imposing an arbitrary binary cutoff.

Among lineages with at least five development models, skin had the lowest median AUC (0.549, n=27), followed by head and neck (0.627, n=18) and bowel (0.645, n=25). Several lineages had median AUC of 1.000. These descriptive comparisons motivate the tissue-of-origin baseline; they do not establish clinical drug efficacy.

![Development-only trametinib response by lineage](../results/figures/eda_lineage_response.png)

Curve-fit R² and AUC were negatively associated (Spearman ρ = −0.637), further motivating the already specified curve-quality sensitivity analyses. No holdout outcomes were accessed or prediction models fit during this EDA step.

Reproduce the three figures and tables after step 9:

```bash
python3 -m pip install -r requirements-eda.txt  # only if needed
python3 src/explore_response.py
python3 -m unittest discover -s tests
```

The plotting script was tested using Python 3.14.6, Matplotlib 3.11.0 and NumPy 2.4.6. Figures and aggregate outputs do not contain cell-line identifiers or per-model response records. Review applicable data terms before sharing.


## E01: mean versus lineage prediction (step 11)

[Baseline results](../results/baselines/e01_baselines.md) | [Aggregate metrics](../results/baselines/e01_baselines.json)

Both predictors were evaluated using the same five frozen development folds, with every prediction made from training-fold outcome means. No holdout labels were read; neither model used gene expression, mutations or curve-fit quality.

| Predictor | Pooled OOF RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---:|---:|---:|
| Global training-fold mean | 0.2033 | 0.1766 | −0.0088 | −0.1151 |
| Training-fold lineage mean | 0.1823 | 0.1459 | 0.1888 | 0.4091 |

Lineage reduced primary RMSE by 10.3% (absolute improvement 0.0210; 95% paired group-bootstrap percentile interval 0.0088–0.0335, conditional on fixed OOF predictions). This is a useful internal benchmark, not final holdout performance. In the prespecified curve R² ≥0.5 subset (n=146), lineage RMSE was 0.2047 versus 0.1959 for the global mean; the apparent advantage is therefore sensitive to the subset and sample size. These subsets have different response distributions and should not be compared directly as interchangeable cohorts.

Reproduce:

```bash
python3 src/run_baselines.py
python3 -m unittest discover -s tests
```

The baseline uses only the Python standard library. Per-model OOF predictions are saved locally under Git-ignored `data/processed/cohort_v1/e01/` to enable matched comparisons against later molecular models.


## E02a: basal gene expression regression (step 12)

[Expression results](../results/expression/e02a_expression.md) | [Aggregate metrics](../results/expression/e02a_expression.json) | [Versioned protocol](../config/e02_expression.json)

Joined all 354 development models to their unique representative DepMap RNA-seq profiles, yielding 19,218 protein-coding gene features (zero missing entries). Within each training fold, rank genes by variance, select up to 1,000, median-impute where necessary, scale expression and fit ridge regression. Alpha is tuned in four inner grouped folds, with the original five outer folds reserved for evaluation. The lineage-adjusted model centers expression and AUC by training-lineage means, fits residuals and adds the lineage mean back. Neither model uses curve-fit R² as a feature. No holdout labels or profiles were used.

| Model | Nested / fixed-fold OOF RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---:|---:|---:|
| Global mean (E01) | 0.2033 | 0.1766 | −0.0088 | −0.1151 |
| Lineage mean (E01) | 0.1823 | 0.1459 | 0.1888 | 0.4091 |
| Expression-only ridge | **0.1558** | **0.1234** | **0.4073** | **0.6377** |
| Lineage-adjusted expression ridge | 0.1606 | 0.1272 | 0.3703 | 0.6029 |

Expression-only reduced primary RMSE by 14.5% relative to the lineage baseline. Lineage-adjusted expression reduced RMSE by 11.9%, suggesting incremental within-lineage signal, not proof of independent or causal gene effects. Both models improved over lineage alone on the prespecified curve-fit subsets, with expression-only performing best by RMSE. These are internal nested-CV estimates; holdout evaluation is still pending.

Reproduce in an environment compatible with the tested Python 3.14.6 dependency versions:

```bash
python3 -m pip install -r requirements-ml.txt   # only if dependencies are missing
python3 src/run_expression.py
python3 -m unittest discover -s tests
```

The script verifies the source expression and frozen development hashes and checks that E01 benchmark metrics reproduce exactly within numerical tolerance. The matrix and per-model predictions stay local under Git-ignored `data/processed/cohort_v1/e02a/`. Only aggregate data are published.


## E03a: core pathway-expression modules (step 13A)

[Module results](../results/pathways/e03a_modules.md) | [Aggregate metrics](../results/pathways/e03a_modules.json) | [Module definitions and sources](../config/e03a_pathway_modules.json)

A fixed Reactome-informed panel of 28 core genes was grouped into five modules covering RAS/RAF, MEK/ERK, PI3K/AKT, mTORC1 effectors and negative regulators (PTEN/TSC1/TSC2). All genes mapped uniquely to the development expression matrix, with zero missing panel entries. The module scores are mean training-standardized transcript abundance, not validated measures of pathway activity or the complete Reactome gene sets. Training-only scores and nested ridge CV follow the same frozen partitions as E02a.

| Predictor | Primary pooled OOF RMSE ↓ | Predictive R² ↑ |
|---|---:|---:|
| Global mean | 0.2033 | −0.0088 |
| Lineage-only | 0.1823 | 0.1888 |
| Modules-only ridge | 0.1976 | 0.0468 |
| Lineage + modules ridge | 0.1779 | 0.2275 |
| Expression-only ridge (E02a) | **0.1558** | **0.4073** |

Lineage plus modules improves RMSE by 0.0044 (2.4%) over lineage alone; conditional paired group-bootstrap interval 0.0003–0.0087. Modules alone are weaker, and expression-wide ridge remains the better predictive benchmark. The module increment is negligible in the strict curve-quality subset. No holdout labels or profiles were used.

```bash
python3 src/run_pathway_modules.py
python3 -m unittest discover -s tests
```

Step 13B uses the matched DepMap 26Q3 genotyped hotspot and damaging mutation matrices and profile metadata. See [download instructions](../data/README.md#step-13b-mutation-inputs). Absent columns or records are not treated as wild type.


## E03b: targeted somatic mutations and expression (step 13B)

[Mutation comparison](../results/mutations/e03b_mutations.md) | [Aggregate QC and metrics](../results/mutations/e03b_mutations.json) | [Protocol](../config/e03b_mutations.json)

All 354 development models had one matching default DNA sequencing profile in the hotspot and damaging matrices (321 WGS and 33 WES). The E03a 28-gene panel mapped to 14 hotspot and 26 damaging gene-category features, with no missing mapped calls. Absent gene columns are omitted, not coded zero. The 75 damaging-matrix columns with unknown Entrez IDs were outside the panel. Collapse documented 1/2 calls to binary presence, keeping mutation categories separate.

| Predictor | Primary pooled OOF RMSE ↓ | Predictive R² ↑ |
|---|---:|---:|
| Lineage-only | 0.1823 | 0.1888 |
| Targeted mutation-only | 0.1851 | 0.1630 |
| Lineage + mutation | 0.1852 | 0.1625 |
| Expression-only (E02a) | 0.1558 | 0.4073 |
| Expression + mutation | 0.1555 | 0.4096 |
| Lineage + expression (E02a) | 0.1606 | 0.3703 |
| Lineage + expression + mutation | 0.1605 | 0.3707 |

Targeted mutation features alone are weaker than lineage. Adding mutations to expression reduces primary RMSE by only 0.00031 (~0.2%); the conditional paired group-bootstrap 95% interval includes zero (−0.00031 to 0.00088). The stricter curve-quality subset slightly favors expression alone. This experiment does **not** establish a meaningful incremental predictive benefit of the targeted mutation panel. The sparse binary panel and unequal feature-block sizes limit interpretation; mutation calls do not prove functional pathway status.

```bash
python3 src/run_mutations.py
python3 -m unittest discover -s tests
```

Reproduce E02a and E03a first to generate the local matched OOF records and panel mapping. E03b verifies raw mutation hashes on repeat runs and keeps all row-level matrices and predictions Git-ignored. No holdout profiles or labels were read.


## Final model and evaluation lock (step 14A)

[Locked protocol report](../results/final/final_protocol_v1.md) | [Alpha/provenance lock](../results/final/final_protocol_v1.json) | [Protocol configuration](../config/final_evaluation_v1.json)

We designate **expression-only ridge** as the primary final model, with lineage-only mean as the primary comparator and RMSE as the primary metric. Adding targeted mutations yielded a development RMSE increment of only 0.000308, with a conditional paired uncertainty interval spanning zero. The simpler expression model is selected before holdout evaluation; all earlier feature ablations remain descriptive secondary comparisons.

Final alphas were selected from the fixed six-value grid using five development folds and pooled RMSE (larger alpha breaks ties). The primary expression alpha is 1,000; all model/cohort-specific final parameters and source/code hashes are locked in the JSON. This tuning CV is not an unbiased performance estimate; the earlier nested OOF results remain the development benchmark. The 88 holdout labels and profiles were not used for model selection.

```bash
python3 src/lock_final_protocol.py
python3 -m unittest discover -s tests
```

The lock fails if its sources, code or results change. Step 14B will fit the fixed-alpha pipelines using development data and save label-free holdout predictions before explicitly reading labels. The evaluation script passed synthetic tests and was executed once after review and commit of the lock (step 14B below). No holdout-based retuning is allowed. Nonlinear models and external/held-out-lineage validation are deferred beyond the current ridge-based study; internal evaluation is not external validation.


## Final internal holdout results (step 14B)

[Held-out evaluation report](../results/final/holdout_v1.md) | [Aggregate metrics and matched comparisons](../results/final/holdout_v1.json)

After the final protocol was committed, the eight fixed-alpha ridge models and two baselines were fit using development data. All predictions for the 88-model holdout and prespecified sensitivity models were persisted locally **before** reading held-out outcomes. The evaluator checked holdout roster membership and verified the labels against the original response source. All 88 models had complete matched mutation features (87 patient/sample groups, 17 represented lineages). No model tuning or selection was performed after opening the holdout.

| Model | Holdout RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |
|---|---:|---:|---:|---:|
| Global mean | 0.1984 | 0.1741 | −0.0033 | undefined |
| Lineage mean (primary comparator) | 0.1840 | 0.1528 | 0.1370 | 0.3653 |
| **Expression-only ridge (locked primary)** | **0.1506** | **0.1249** | **0.4218** | **0.6342** |
| Lineage + expression | 0.1717 | 0.1387 | 0.2479 | 0.5443 |
| Modules-only | 0.1902 | 0.1647 | 0.0771 | 0.2925 |
| Lineage + modules | 0.1756 | 0.1437 | 0.2135 | 0.4791 |
| Mutation-only | 0.1863 | 0.1535 | 0.1153 | 0.4087 |
| Lineage + mutation | 0.1697 | 0.1386 | 0.2654 | 0.5196 |
| Expression + mutation | 0.1498 | 0.1240 | 0.4279 | 0.6470 |
| Lineage + expression + mutation | 0.1701 | 0.1365 | 0.2624 | 0.5531 |

The locked primary expression model reduced RMSE by **18.1%** relative to lineage alone (absolute improvement 0.0334; 95% conditional paired patient/sample-group bootstrap interval 0.0121–0.0537). MAE improved by 0.0279 (interval 0.0097–0.0460). The primary comparison also favored expression in both prespecified curve-quality subsets (n=75 and n=33). The secondary expression + mutation model gave only 0.0008 incremental RMSE improvement over expression alone (interval −0.0010–0.0026), consistent with the limited additional mutation signal in development. It is not promoted based on holdout performance.

One primary-model prediction was outside the observed [0,1] AUC range and was retained according to the frozen no-clipping protocol. There were no unseen-lineage fallbacks in the primary holdout. These are internal holdout estimates (aggregate feasibility summaries predated splitting), not external validation, clinical outcomes or causal biomarker evidence.

For provenance, the one-time script was run after committing the lock:

```bash
python3 src/evaluate_holdout.py --evaluate-frozen-holdout
```

**Do not rerun on this workspace.** The evaluator refuses an existing holdout evaluation/access marker. The versioned reports are the preserved results; individual predictions remain local and Git-ignored. A fresh reproduction requires the same source files, locked code and dependencies. Further model selection on these holdout outcomes would require a new independent validation set.


## Final scientific interpretation (step 14C)

[Final interpretation and figures](../results/final/interpretation_v1.md) | [Aggregate summary and source checksums](../results/final/interpretation_v1.json)

![Development and locked internal holdout RMSE across feature sets](../results/figures/final_model_rmse.png)

The primary expression model improves on the lineage benchmark in the full holdout and both prespecified curve-quality subsets. Compact pathway-component modules capture less predictive information than broad expression, and targeted binary mutation features add little incremental information to expression. These results motivate further study rather than establishing causal biomarkers or clinical utility.

- [Paired RMSE improvement intervals](../results/figures/final_paired_improvements.png)
- [Mutation category coverage and prevalence](../results/figures/final_mutation_panel.png)

Recreate these figures using only the committed aggregate reports (no model fitting or holdout access):

```bash
python3 -m pip install -r requirements-eda.txt
python3 src/summarize_final_results.py
```
