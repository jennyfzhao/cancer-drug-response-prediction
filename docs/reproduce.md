# Reproduction guide

The completed study is preserved as versioned aggregate reports. Use the first workflow for a quick, data-free reproducibility check; use the second only in a separate research workspace to reproduce the original protocol without modifying the portfolio results.

## 1. Verify and recreate figures (no downloads)

From the repository root using Python 3.14.6 (the original run used Anaconda):

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-ml.txt -r requirements-eda.txt
python src/verify_results.py
python -m unittest discover -s tests
python src/summarize_final_results.py
```

The verifier checks the existing final protocol's file hashes, summary input hashes, agreement of split and protocol identifiers, and rederives interpretation summaries from the aggregate JSON. It requires no raw data or model fitting. It establishes internal consistency against the saved hashes, not independent verification of the raw datasets or clinical validity. Figure regeneration does not load row-level predictions, labels or expression profiles. PNG bytes can differ across fonts and platforms.

## 2. Reproduce the historical model workflow

Use a separate clone at the pre-holdout protocol commit (`239bbee`) to preserve the original locked code, configurations and development reports. Do not delete any holdout markers or committed results in your main portfolio checkout.

```bash
git clone https://github.com/jennyfzhao/cancer-drug-response-prediction.git trametinib-reproduction
cd trametinib-reproduction
git checkout --detach 239bbee
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-ml.txt -r requirements-eda.txt
```

Download the original source files following [data acquisition instructions](../data/README.md). Use the exact 26Q3 DepMap and 19Q4 PRISM releases and unchanged filenames. Review original provider terms. A later release is a different experiment. Raw inputs and patient/sample-level generated files must remain local.

### Original run order

| Stage | Command from repository root |
|---|---|
| Input and screen audits | `python src/audit_inputs.py` then `python src/audit_screens.py` |
| Cohort QC and split | `python src/audit_cohort.py` then `python src/freeze_cohort.py` |
| Development EDA | `python src/explore_response.py` |
| Baselines (E01) | `python src/run_baselines.py` |
| Expression (E02a) | `python src/run_expression.py` |
| Pathway modules (E03a) | `python src/run_pathway_modules.py` |
| Matched mutations (E03b) | `python src/run_mutations.py` |
| Verify/recompute original protocol lock | `python src/lock_final_protocol.py` |
| Synthetic test suite | `python -m unittest discover -s tests` |

These scripts regenerate prior outputs in the separate checkout. The final protocol lock rejects changes to frozen inputs, source code, dependencies or saved provenance; cross-platform differences can cause checksum mismatches even when numerical results broadly agree. Stop and investigate rather than edit expected checksums or disable guards. The full raw-data workflow was originally run locally; it has not been rerun as part of portfolio finalization.

The historical final evaluation was explicitly executed after committing the lock:

```bash
python src/evaluate_holdout.py --evaluate-frozen-holdout
```

Only run that command in a fresh reproduction with the original lock verified and no prior evaluation or access marker. It fixes all predictions before reading outcomes and refuses repeat evaluations. The original results are saved in commit `2e9adee`; compare against [holdout metrics](../results/final/holdout_v1.md), not just the lowest RMSE. Do not use these held-out outcomes for any further model or hyperparameter selection.

## 3. Key provenance and checks

- [Input manifest](../results/audit/input_manifest.json) records the original metadata, expression and response file hashes.
- [Frozen cohort/split report](../results/audit/split_v1.md) records sample-group counts and the assignment digest.
- [Mutation integration report](../results/mutations/e03b_mutations.json) contains source hashes and coverage checks.
- [Final protocol lock](../results/final/final_protocol_v1.json) binds the final hyperparameters, sources and prior results.
- [Final report](../results/final/holdout_v1.json) preserves all scored internal holdout comparisons.
- [Interpretation JSON](../results/final/interpretation_v1.json) records the aggregate sources used for figures.

For research design and chronological decisions, refer to the [experimental design](experimental_design.md), [detailed study report](study_report.md), and [research log](research_log.md).
