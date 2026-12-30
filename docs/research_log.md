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
