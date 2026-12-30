# Results

- [Feasibility](audit/feasibility.md), [screen comparison](audit/screen_comparison.md), [cohort quality](audit/cohort_qc.md) and [frozen split](audit/split_v1.md) document cohort construction.
- [Development-only exploratory analysis](eda/development_response.md) contains response distributions, lineage summaries and curve-quality comparisons, with reproducible figures in `figures/`.
- [E01 baseline prediction results](baselines/e01_baselines.md) contain development-only mean and lineage CV benchmarks and prespecified curve-quality sensitivity analyses. Holdout outcomes were reserved for the single final evaluation.
- Individual model records and processed inputs stay local. Share aggregate outputs only after reviewing applicable provider terms.
- [E02a expression regression](expression/e02a_expression.md) compares expression-only and lineage-adjusted ridge models via nested development CV, with paired E01 baselines.
- [E03a pathway module comparison](pathways/e03a_modules.md) tests five core signaling-component abundance modules with the same nested development folds; mutation integration is reported separately.
- [E03b matched mutation regression](mutations/e03b_mutations.md) compares targeted hotspot/damaging mutation predictors and expression integration under the same nested CV; includes aggregate source provenance and coverage.
- [Final evaluation protocol lock](final/final_protocol_v1.md) specifies the primary expression model, fixed final alphas and secondary comparisons. The protocol was committed before explicit evaluation.
- [Locked internal holdout evaluation](final/holdout_v1.md) reports primary and secondary models with matched comparisons, conditional bootstrap intervals and sensitivity cohorts. No holdout-based retuning.
- [Final scientific interpretation](final/interpretation_v1.md) summarizes locked results, paired uncertainty and mutation-panel coverage; figures are generated from aggregate reports only.
- Run `python src/verify_results.py` from the repository root to verify saved provenance and summary consistency without downloading raw data. See [reproduction guide](../docs/reproduce.md).
