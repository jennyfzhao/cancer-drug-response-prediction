# Research log

## 2026-12-30 — Project setup

- Question: Can pathway-informed features predict trametinib sensitivity beyond tissue-of-origin?
- Decision: Begin with PRISM dose-response and DepMap expression/metadata because model identifiers facilitate integration; postpone mutations and GDSC until feasibility is checked.
- Status: Data not downloaded or audited yet.
- Next: Download files using data/README.md; record releases and run audit.

## Template for future entries

- Date / experiment ID:
- Biological question and prespecified hypothesis:
- Inputs, release versions and configuration:
- Command and commit:
- Observed results (link tables/figures):
- Interpretation, uncertainty and limitations:
- Decision and next experiment:

## 2026-12-30 — Phase 0 feasibility and screen audit

- Inputs: DepMap Public 26Q3 Model.csv, protein-coding RNA-seq expression and downloaded release README; PRISM 19Q4 secondary curve fits plus metadata and README.
- Commands: `python3 src/audit_inputs.py`; `python3 src/audit_screens.py`.
- Observed: 923 exact trametinib rows, all with finite AUC; 911 rows with ACH identifiers across 478 distinct models, all matched to metadata; 476 matched to default model expression profiles (99.6%). 433 models have repeated curves.
- Investigation: these repeated measurements occur across HTS002 and MTS010, with no duplicate eligible model within either screen. The PRISM README identifies MTS010 as a technical redo and recommends it when available.
- Screen comparison: 466 HTS002 and 445 MTS010 STR-passing models with valid identifiers and finite AUC; 464 and 443 respectively also match metadata and expression. Among 433 paired models, Spearman rho = 0.790 and median absolute AUC difference = 0.116. Median AUC is 0.731 versus 0.864, respectively. These differences are descriptive and not proof of causal screen effects.
- Provisional decision: MTS010-only primary cohort to avoid mixing screen batches; use paired HTS002 for technical sensitivity analysis, not independent validation. Evaluate curve fit quality before locking inclusion rules. Median R² is 0.387 for MTS010 and 0.492 for HTS002; avoid arbitrary fit-quality exclusions before examining distributions and source methods.
- Cohort contains uneven lineages (e.g. lung 89, skin 36, pancreas 30). Six known patient IDs have multiple models in the MTS010 overlap; use patient-aware grouping when possible. Verify which lineages represent cancer models before eligibility is finalized.
- Outputs: [feasibility](../results/audit/feasibility.md) and [screen comparison](../results/audit/screen_comparison.md).
- Next: investigate response distributions, fit-quality flags and cancer-model eligibility, then define cohort and split strategy before modeling.

## 2026-12-30 — Step 8: candidate cohort and curve-fit QC

- Command: `python3 src/audit_cohort.py`; synthetic checks: `python3 -m unittest discover -s tests` (8 passed).
- Inputs and screen: same release files and MTS010 preference as the phase 0 audit.
- Candidate eligibility: require exactly one default expression profile, model metadata, cell-line type, nonblank disease/lineage/DepMap model type, no explicitly non-cancerous disease or annotated engineering. Missing OncoTree code alone does not exclude a model because the DepMap README permits custom model types.
- Observed: 445 STR-passing finite-AUC MTS010 models before metadata/expression QC; 2 missing or nonunique default expression profiles and 1 explicitly non-cancerous fibroblast excluded; 442 provisional cancer cell-line candidates across 21 lineages. Four models with missing OncoTree codes have explicit cancer-related disease annotations (two Rhabdoid Cancer and two SMARCA4-deficient undifferentiated tumor). All candidates have a patient identifier; six identifiers are shared by multiple models.
- Response: fitted AUC median 0.864 (Q1 0.655, Q3 1.000); curve-fit R² median 0.386 (Q1 0.094, Q3 0.645). No missing R², but the supplied parameter file does not contain the convergence column described in its README.
- Sensitivity: minimum curve R² of 0, 0.25, 0.50 and 0.75 retains 388, 272, 179 and 68 models respectively. Median AUC shifts toward lower values as filtering becomes stricter. Thus thresholding is potentially selection-biased rather than a neutral QC operation. These cutoffs were explored descriptively, not chosen using predictive performance.
- Decision pending: recommend retaining all 442 candidates for the main endpoint analysis and prespecifying fit-threshold sensitivity analyses, subject to confirming source endpoint interpretation and eligibility before freezing grouped splits. Shared patient/sample identifiers must stay within a single split.
- Outputs: [QC audit](../results/audit/cohort_qc.md) and [aggregate JSON](../results/audit/cohort_qc.json). No model-level data are exported. No predictive model has been fitted.

## 2026-12-30 — Step 9: freeze cohort and evaluation protocol (v1)

- Decision: retain all 442 QC-eligible MTS010 cancer cell lines with no curve-fit R² cutoff; use continuous fitted viability AUC. Use R² ≥ 0 and ≥ 0.5 as prespecified predictive sensitivity subsets, without changing the group assignments.
- Commands: `python3 src/freeze_cohort.py`; `python3 -m unittest discover -s tests` (12 tests passed). The script checks the raw CSV hashes, regenerates eligibility, and locks the outcome-blind split using the versioned protocol and assignment checksum.
- Observed: 436 unique DepMap PatientID groups; 354 development models (349 groups) and 88 holdout models (87 groups). No shared group IDs. Five development folds have 71, 71, 71, 71 and 70 models. All 21 lineages in development, 17 in holdout: Ampulla of Vater, Bowel, Peripheral Nervous System and Thyroid absent from holdout.
- Limitation: the split is not lineage-stratified. PatientID describes a shared tissue sample, not necessarily a unique donor. Full-cohort aggregate AUC summaries were observed before splitting; the holdout is internal and partially characterized, though individual outcome values were not used to assign models. Reserve holdout labels for final evaluation and do not reroll the split.
- Outputs: [protocol](../config/cohort_v1.json), [split audit](../results/audit/split_v1.md), [aggregate JSON](../results/audit/split_v1.json); row-level local files under Git-ignored data/processed/cohort_v1/. No prediction model has been fitted.
- Next: development-only exploratory response analysis, then group-aware mean and lineage baselines with fixed CV folds.

## 2026-12-30 — Step 10: development-only response EDA

- Command: `python3 src/explore_response.py`; 15 synthetic-data tests passed. Figure dependencies recorded in requirements-eda.txt (Python 3.14.6, Matplotlib 3.11.0, NumPy 2.4.6 tested).
- Development set: 354 models (349 patient/sample groups). The script verifies the frozen assignment checksum and exact development membership, reads the development label file only, and exports aggregate statistics, not model-specific observations.
- Findings: median fitted AUC 0.864 (IQR 0.653–1.000), 141/354 (39.8%) at least 0.95 and 128/354 exactly 1. This upper-end concentration motivates continuous regression metrics and later error analysis by response range. No cutoff is interpreted as clinical response.
- Lineage: among groups with at least five development models, lowest median AUC in skin (0.549, n=27), head and neck (0.627, n=18), bowel (0.645, n=25), and pancreas (0.695, n=23). Five lineages had median AUC of 1.000. These unadjusted descriptive patterns motivate testing a lineage-only baseline rather than claiming tissue-specific causal sensitivity.
- Curve quality: AUC vs curve-fit R² Spearman ρ = −0.637. Median AUC is 1.000 for the two lowest curve-fit strata, compared with 0.518 for R² ≥0.75 (n=55). This association reinforces the already frozen sensitivity analyses; no curve-fit cutoff added to primary eligibility and no fit-quality predictors.
- Limitations: results describe development cell lines, not clinical outcomes. Lineages have unequal sample sizes; groups with fewer than five models retain their counts but not AUC summaries (all still included in cohort). IQRs represent observed dispersion, not confidence intervals. Holdout labels were not read.
- Outputs: [EDA report](../results/eda/development_response.md), aggregate JSON and three figures in results/figures/.
- Next: fixed-fold mean and lineage-only prediction baselines with out-of-fold metrics, followed by molecular feature models.

## 2026-12-30 — Step 11 / E01: development prediction baselines

- Question: does lineage alone improve fitted trametinib AUC prediction beyond a global training-fold mean?
- Command: `python3 src/run_baselines.py`; `python3 -m unittest discover -s tests` (19 passed). Both predictors use the same five frozen group-disjoint development folds. Predict unseen lineages with the corresponding training-fold global mean; one fallback in the primary analysis.
- Primary pooled OOF results (n=354): mean RMSE 0.2033, MAE 0.1766, predictive R² −0.0088, Spearman −0.1151; lineage RMSE 0.1823, MAE 0.1459, predictive R² 0.1888, Spearman 0.4091. RMSE improved by 0.0210 (10.3%); conditional paired patient/sample-group bootstrap percentile interval 0.0088–0.0335 (2,000 replicates, seed 42). MAE improved by 0.0307 (interval 0.0209–0.0407). Lineage RMSE was lower in four of five folds.
- Sensitivity: curve-fit R² ≥0 (n=313), mean RMSE 0.2058 vs lineage 0.1871; curve-fit R² ≥0.5 (n=146), mean RMSE 0.1959 vs lineage 0.2047. The primary advantage is not uniform across QC subsets; differing outcome distributions and sample sizes prevent direct cross-cohort performance comparisons. No curve quality predictor or new cutoff introduced.
- Uncertainty: group bootstrap resamples fixed paired OOF errors; does not refit models or capture all training uncertainty. Pooled mean prediction varies slightly by fold even though the within-fold predictor is constant; predictive R² is not the dose-response curve-fit R².
- Outputs: [E01 results](../results/baselines/e01_baselines.md), aggregate JSON and local Git-ignored OOF prediction tables. Holdout labels were not read.
- Next: integrate default-profile expression and compare expression-only and lineage-plus-expression models using the same development folds, with feature selection and scaling fitted inside training folds.

## 2026-12-30 — Step 12 / E02a: basal expression ridge regression

- Question: does basal expression improve trametinib response prediction beyond tissue lineage?
- Command: `python3 src/run_expression.py`; `python3 -m unittest discover -s tests` (24 passed). Tested Python 3.14.6, NumPy 2.4.6, SciPy 1.18.0, scikit-learn 1.9.0 and threadpoolctl 3.5.0. CI updated to install the versioned ML dependencies with Python 3.14; local tests verified, remote CI not yet verified.
- Matrix: 354 development cell lines × 19,218 protein-coding genes from unique default expression profiles; no missing expression entries. Expression source and frozen assignment/development hashes checked. Holdout expression profiles and labels not used.
- Model protocol: up to 1,000 genes by training-only variance with ≥80% observed; training median imputation and scaling; ridge alpha tuned from six values (0.1–10000) in four inner group-disjoint folds for each of five outer folds. Lineage-adjusted model centers expression and AUC within training lineage, fits residuals and adds lineage mean back; unseen lineages use global means. No clipping or curve-fit quality predictors.
- Primary pooled outer OOF: expression-only RMSE 0.1558, MAE 0.1234, R² 0.4073, Spearman 0.6377; lineage-adjusted RMSE 0.1606, MAE 0.1272, R² 0.3703, Spearman 0.6029. Both improve on lineage RMSE 0.1823 (14.5% and 11.9% reductions). Conditional paired group-bootstrap RMSE improvements 0.0265 [0.0174, 0.0361] and 0.0217 [0.0141, 0.0298]. All primary outer folds selected alpha=1000 for both models. Baseline E01 metrics reproduced.
- Sensitivity: at curve R² ≥0, expression-only RMSE 0.1601 and adjusted 0.1657 vs lineage 0.1871 (n=313); at ≥0.5, expression-only 0.1679 and adjusted 0.1899 vs lineage 0.2047 (n=146). Direction of both expression improvements over lineage holds across subsets; differences in cohort composition preclude direct cross-subset comparisons.
- Interpretation: transcriptomic features add useful internal predictive signal; expression-only may encode lineage, whereas adjusted performance improves beyond lineage within this design. No mechanistic causal claims, no holdout assessment, and conditional bootstrap intervals do not capture model-refitting uncertainty.
- Outputs: [E02a report](../results/expression/e02a_expression.md), [aggregate JSON](../results/expression/e02a_expression.json), [protocol](../config/e02_expression.json). Development expression matrix and per-model OOF outputs local/Git-ignored under data/processed/cohort_v1/e02a/.
- Next: acquire a version-matched somatic mutation table and document mutation coverage, harmonize gene IDs and obtain versioned pathway signatures to compare additional feature classes.

## 2026-12-30 — Step 13A / E03a: core pathway component expression modules

- Question: can a compact biology-informed expression representation improve prediction over lineage and how does it compare with the wider transcriptomic model?
- Commands: `python3 src/run_pathway_modules.py`; `python3 -m unittest discover -s tests` (27 passed). Source and frozen assignment/development hashes verified; generalized nested evaluator with E02a defaults intact.
- Panel: 28 manually defined core signaling-component genes, all mapped uniquely with zero missing panel values in 354 development models. Five fixed modules: RAS/RAF, MEK/ERK, PI3K/AKT, mTORC1 effectors and PI3K/mTOR negative regulators. Sources: Reactome stable R-HSA-5673001, R-HSA-5673000, R-HSA-2219528, R-HSA-165159. This is not the full Reactome sets or a validated pathway activity signature.
- Method: training-only gene z-scores averaged within modules, fit expression-module ridge and lineage-adjusted module ridge; same E02a alpha grid, fixed nested folds, model comparisons and curve-quality subsets. No holdout profiles or labels read.
- Primary pooled OOF metrics: module only RMSE 0.1976, MAE 0.1666, R² 0.0468, Spearman 0.2481; lineage + modules RMSE 0.1779, MAE 0.1398, R² 0.2275, Spearman 0.4743. Increment relative to lineage 0.0044 (2.4% RMSE improvement; conditional group bootstrap interval 0.0003–0.0087). Module-only model is weaker than lineage; E02a expression-only RMSE 0.1558 remains best.
- Sensitivity: lineage + modules RMSE 0.1827 vs lineage 0.1871 at curve R² ≥0 (n=313); 0.2045 vs 0.2047 at ≥0.5 (n=146). Strict subset shows negligible improvement. No threshold changes.
- Limitations: mRNA abundance of pathway components does not measure phosphorylation, pathway activity, mutation or causality. Compact scores lose information compared with wider RNA profiles. Results are internal CV and bootstrap intervals are conditional on fixed OOF predictions.
- Outputs: [module report](../results/pathways/e03a_modules.md), aggregate JSON, [versioned panel](../config/e03a_pathway_modules.json); row-level OOF tables remain local/Git-ignored.
- Next: obtain DepMap Public 26Q3 OmicsSomaticMutationsMatrixHotspot.csv, OmicsSomaticMutationsMatrixDamaging.csv and OmicsProfiles.csv; audit actual matrix and metadata coverage before mutation modeling. No mutation data yet downloaded or modeled.

## 2026-12-30 — Step 13B / E03b: targeted somatic mutations and matched multi-omics

- Inputs: downloaded DepMap 26Q3 OmicsSomaticMutationsMatrixHotspot.csv, OmicsSomaticMutationsMatrixDamaging.csv and OmicsProfiles.csv. Source hashes recorded in report. Matching: all 354 development models have unique corresponding default DNA sequencing IDs and condition IDs in both matrices and profile metadata (321 WGS, 33 WES). No missing mapped panel calls. The damaging matrix has 75 columns with unknown Entrez IDs outside the selected panel.
- Feature policy: 28 E03a panel genes, 14 hotspot and 26 damaging category-specific columns available (40 binary feature candidates). Map exact gene symbol plus Entrez header. Omit missing category columns (14 hotspot, 2 damaging), never assign them zero. Binary presence from codes 1/2; 0 indicates no called mutation in that matrix category, not comprehensive wild type. Training-only minimum three positive and three negative cases yields 13–18 mutation features in primary outer training folds.
- Commands: `python3 src/run_mutations.py`; `python3 -m unittest discover -s tests` (31 passed). Train mutation-only, lineage+mutation, expression+mutation, lineage+expression+mutation with same nested grouped folds/alpha grid. Standardize per feature, not equal-weight blocks. Expression selection remains training-only; E01 and E02a matched performance/OOF alignment verified. All row-level predictions and matrices stay local and Git-ignored.
- Primary pooled OOF: mutation-only RMSE 0.1851, MAE 0.1562, R² 0.1630, Spearman 0.3735; lineage+mutation RMSE 0.1852; expression+mutation RMSE 0.1555, MAE 0.1231, R² 0.4096, Spearman 0.6360; lineage+expression+mutation RMSE 0.1605. Matched expression-only RMSE 0.1558. Increment 0.000308 (0.2%); conditional paired bootstrap 95% interval [−0.000310, 0.000884] includes zero. Increment over lineage+expression 0.000048, interval [−0.000561, 0.000602]. Do not claim meaningful mutation benefit.
- Sensitivity: expression+mutation RMSE 0.1597 vs 0.1601 expression-only at curve R² ≥0 (n=313); 0.1684 vs 0.1679 at R² ≥0.5 (n=146). No cutoff changes. Sparse targeted panel, binary coding, DNA callability uncertainty and expression block size constrain comparisons.
- Outputs: [E03b results](../results/mutations/e03b_mutations.md), aggregate JSON, [versioned protocol](../config/e03b_mutations.json). Holdout profiles/labels not used.
- Next: lock final model comparison and hyperparameter selection protocol using development evidence, then perform single final internal holdout evaluation and biological interpretation. External transfer validation is separate and not yet performed.

## 2026-12-30 — Step 14A: final model and evaluation protocol lock

- Decision: primary expression-only ridge versus lineage-only mean, RMSE as primary metric. Expression+mutation has slightly lower development RMSE but improvement only 0.000308, conditional paired interval spanning zero; prefer simpler primary model. All prior families remain descriptive secondary ablations. No nonlinear models or external/held-out-lineage claims in the current locked ridge study.
- Commands: `python3 src/lock_final_protocol.py`; `python3 -m unittest discover -s tests` (37 passed, including synthetic label-free prediction, missing mutation coverage and holdout-label guard tests).
- Final tuning: all five frozen development folds, pooled RMSE, same alpha grid and training-only transformations for each model and each previously fixed curve-quality subset. Primary expression and lineage+expression alpha=1000; modules and lineage+modules=100; mutation=10, lineage+mutation=100; expression+mutation and lineage-adjusted combined=1000. Sensitivity-specific alphas recorded in JSON. Tuning scores are selection statistics, not independent performance.
- Locked evaluation plan: fixed 88-model internal holdout, expression vs lineage primary, all prior ablations descriptive; report RMSE, MAE, predictive R², Spearman and conditional fixed-prediction patient/sample-group bootstrap intervals. Mutation-complete cases compared against matched comparators, no missing calls recoded as zero. Sensitivity models trained in fixed development subsets before any holdout label reads.
- Provenance: lock hashes the prior configurations, source files, prior reports, evaluator and shared model-preparation code. Actual evaluator prepared but not executed with real holdout data. Its default invocation refuses access without the explicit evaluation flag; no access marker exists. The holdout assignments file was inspected for roster count only, not expression profiles or labels.
- Outputs: [protocol](../config/final_evaluation_v1.json), [lock report](../results/final/final_protocol_v1.md), [lock JSON](../results/final/final_protocol_v1.json). No holdout performance results yet.
- Next: review/commit the lock, then explicitly authorize step 14B; generate predictions from fixed development-trained models before opening holdout outcomes, and report biological interpretation without retuning.

## 2026-12-30 — Step 14B: one-time locked internal holdout evaluation

- Final protocol committed before access (commit 239bbee). Command: `python3 src/evaluate_holdout.py --evaluate-frozen-holdout`; 37 synthetic tests passed before execution. The evaluation completed successfully once. The script verified source/code hashes, saved all model predictions locally before reading holdout labels, recorded the access marker, and verified fitted labels against the original PRISM source. No settings changed and no retraining after accessing labels.
- Primary cohort: all 88 held-out models, 87 patient/sample groups, 17 lineages, complete matched mutation coverage; no unseen-lineage fallbacks. Expression-only ridge RMSE 0.1506, MAE 0.1249, predictive R² 0.4218, Spearman 0.6342; lineage comparator RMSE 0.1840, MAE 0.1528, predictive R² 0.1370, Spearman 0.3653. Global mean RMSE 0.1984.
- Primary improvement: RMSE decrease 0.0334 (18.1%), conditional paired group bootstrap 95% interval 0.0121–0.0537. MAE decrease 0.0279, interval 0.0097–0.0460. One primary prediction outside observed AUC bounds was not clipped per locked protocol. Intervals condition on fixed fitted holdout predictions, not retraining uncertainty.
- Secondary: modules-only RMSE 0.1902; lineage+modules 0.1756; mutation-only 0.1863; lineage+mutation 0.1697; expression+mutation 0.1498; lineage+expression 0.1717; lineage+expression+mutation 0.1701. Adding targeted mutations to expression yields increment 0.0008 with interval −0.0010–0.0026; the expression-only primary remains locked, no promotion based on holdout performance.
- Sensitivities: curve R² ≥0 (n=75), expression RMSE 0.1505 vs lineage 0.1917, increment 0.0413 [0.0204, 0.0625]; ≥0.5 (n=33), expression 0.1357 vs lineage 0.1850, increment 0.0493 [0.0184, 0.0833]. All subsets complete for mutations; different subset distributions preclude simple cross-subset performance comparisons.
- Outputs: [holdout report](../results/final/holdout_v1.md) and [aggregate metrics](../results/final/holdout_v1.json). Predictions and access marker are under Git-ignored data/processed/cohort_v1/final_v1/. The evaluator guards against accidental repeat evaluation.
- Interpretation: expression contributes useful incremental predictive information beyond lineage in this fixed internal holdout. Targeted mutation addition is small and uncertain. Results are not external validation or causal/clinical biomarkers; aggregate cohort response summaries were inspected before split creation. Further modeling choices would need separate independent validation.
- Next: biological interpretation and final aggregate figures without model retuning.

## 2026-12-30 — Step 14C: final interpretation and aggregate figures

- Generated comparative development/holdout RMSE, paired conditional bootstrap intervals across curve-quality cohorts, and development mutation-panel prevalence/coverage from the six versioned aggregate source reports. Assignment hashes and matched cohort sizes are checked; absent mutation-category columns are distinguished from observed zero counts.
- Commands: `python3 src/summarize_final_results.py`; `python3 -m unittest discover -s tests`. No row-level inputs, labels, predictions, training or hyperparameter changes. The primary model and protocol remain locked.
- Findings: broad expression reduces RMSE relative to lineage by 18.1% in the fixed internal holdout, with the same direction in both prespecified sensitivity cohorts. Compact pathway-component expression modules capture less predictive information; targeted mutations add little to broad expression under this design. These are predictive associations, not pathway-activity measurements, causal biomarkers or clinically validated outcomes.
- Outputs: [final interpretation](../results/final/interpretation_v1.md), [source checksums and summary](../results/final/interpretation_v1.json), and three final figures in `results/figures/`.
- Next: portfolio presentation and reproducibility review; no further holdout-based model selection.

## 2026-12-30 — Step 15: final portfolio and reproducibility review

- Reorganized the repository landing page around the research question, locked primary results, study workflow, data types, reproducibility and limitations. Archived the complete previous study narrative in [study report](study_report.md).
- Added a [reproduction guide](reproduce.md) distinguishing data-free aggregate verification and figure regeneration from raw-data historical reproduction at the pre-holdout lock commit. No modeling or held-out outcome access in this step.
- Added a standard-library aggregate provenance verifier and synthetic tamper/missing-file checks, plus an aggregate verification check in the GitHub Actions workflow. Verified 21 locked artifacts and six figure-summary source hashes, split/protocol agreement and summary consistency; 42 local tests pass.
- Reviewed local Markdown links and tracked files; no raw data, processed data, row-level tables or models tracked. No new scientific conclusions, analysis settings or locked reports changed. External validation, nonlinear modeling and a reusable code license remain outside the finalized scope.
