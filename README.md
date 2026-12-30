# Multi-omics prediction of trametinib response in cancer cell lines

**Jenny Zhao** · Independent computational oncology project · December 2026

![Python](https://img.shields.io/badge/Python-3.14-3776AB?logo=python&logoColor=white)
![scikit-learn](https://img.shields.io/badge/scikit--learn-ridge_regression-F7931E?logo=scikit-learn&logoColor=white)
[![Synthetic workflow tests](https://github.com/jennyfzhao/cancer-drug-response-prediction/actions/workflows/tests.yml/badge.svg)](https://github.com/jennyfzhao/cancer-drug-response-prediction/actions/workflows/tests.yml)

## Research question

Can basal RNA expression, targeted oncogenic alterations and pathway-level features predict sensitivity to the MEK inhibitor **trametinib** beyond tissue of origin?

This study integrates DepMap molecular profiles with PRISM drug-response measurements, compares eight regularized molecular models against two non-molecular baselines, and evaluates a primary model selected before opening a fixed internal holdout. It investigates the relative predictive contribution of transcriptomic, genomic and pathway-component features rather than treating a more complex multi-omics model as inherently better.

## Key results

| 442 cancer cell-line models | 354 development models | 88 held-out models |
|---:|---:|---:|
| 436 patient/sample groups | 5 fixed grouped CV folds | 0 overlapping patient/sample groups |

**The locked expression-only ridge model reduced holdout RMSE by 18.1% compared with the lineage-only baseline** (0.1840 → 0.1506). The paired conditional 95% bootstrap interval for absolute RMSE reduction was 0.0121–0.0537.

![Development and locked internal holdout RMSE across ten models](results/figures/final_model_rmse.png)

| Feature set / model | Development OOF RMSE ↓ | Holdout RMSE ↓ | Holdout predictive R² ↑ |
|---|---:|---:|---:|
| Global mean | 0.2033 | 0.1984 | −0.0033 |
| Lineage mean (primary comparator) | 0.1823 | 0.1840 | 0.1370 |
| **Expression-only ridge (locked primary)** | **0.1558** | **0.1506** | **0.4218** |
| Lineage + expression | 0.1606 | 0.1717 | 0.2479 |
| Lineage + pathway modules | 0.1779 | 0.1756 | 0.2135 |
| Targeted mutations only | 0.1851 | 0.1863 | 0.1153 |
| Expression + targeted mutations | 0.1555 | 0.1498 | 0.4279 |

The primary model also achieved holdout MAE **0.1249** and Spearman correlation **0.6342**. All molecular development estimates use nested grouped cross-validation; baselines use the same outer folds. The primary model was fixed using development evidence, not chosen retrospectively by holdout rank.

- **Transcriptomic signal:** expression improved prediction over lineage alone in the full holdout and both prespecified curve-quality subsets.
- **Pathway-level signal:** compact MAPK and PI3K–AKT–mTOR component modules were less predictive than broader RNA expression.
- **Mutation integration:** adding targeted mutations to expression reduced holdout RMSE by only 0.0008 (conditional paired interval −0.0010 to 0.0026). This does not establish a meaningful incremental benefit of the tested mutation panel.

[Full holdout metrics](results/final/holdout_v1.md) · [Scientific interpretation](results/final/interpretation_v1.md) · [Paired comparison intervals](results/figures/final_paired_improvements.png) · [Mutation coverage](results/figures/final_mutation_panel.png)

## Data and biological features

| Source | Data used |
|---|---|
| [DepMap Public 26Q3](https://depmap.org/portal/data_page/?tab=allData) | Model metadata, basal protein-coding gene expression (log₂(TPM+1)), default DNA profile metadata and hotspot/damaging mutation matrices |
| [PRISM Repurposing 19Q4](https://doi.org/10.6084/m9.figshare.9393293.v4) | Fitted trametinib viability AUC from the secondary MTS010 screen; HTS002 evaluated as a paired technical screen, not an independent validation cohort |
| [Reactome](https://reactome.org/) | Context for a manually defined 28-gene panel grouped into five core signaling-component expression modules |

The continuous endpoint is fitted **in-vitro viability AUC**, where lower values are interpreted as greater sensitivity across the assayed range. The dataset documentation does not establish the exact AUC normalization convention. The panel includes core MAPK and PI3K–AKT–mTOR components; module scores describe basal RNA abundance, not validated pathway activity. Mutation calls preserve the distinction between absent matrix columns and observed zeros.

[Data acquisition and citations](data/README.md) · [Panel definitions](config/e03a_pathway_modules.json)

## Analysis workflow

```mermaid
flowchart TD
    A["DepMap metadata, expression and mutations"] --> C["Identity, profile and quality checks"]
    B["PRISM trametinib dose response"] --> C
    C --> D["Frozen eligible cohort: 442 models"]
    D --> E["Development: 354 models"]
    D --> F["Locked internal holdout: 88 models"]
    E --> G["EDA and nested grouped CV"]
    G --> H["Mean, lineage and molecular feature comparisons"]
    H --> I["Lock primary model and hyperparameters"]
    I --> J["Refit on development; save predictions"]
    F -->|Profiles only| J
    J --> K["One-time holdout scoring"]
    F -->|Labels after predictions saved| K
    K --> L["Aggregate figures and interpretation"]
```

- **Data harmonization:** exact DepMap identifiers and representative profiles; screen comparison, eligibility checks and SHA-256 input provenance.
- **Leakage controls:** split by shared patient/tissue-sample identifiers; fixed outer folds and nested inner tuning; preprocessing and feature selection fitted inside training folds.
- **Model design:** ridge regression with up to 1,000 training-selected variable genes, five fixed component-expression modules and targeted binary mutations, with lineage-adjusted comparisons.
- **Evaluation:** locked expression-only primary model (alpha = 1,000); RMSE, MAE, predictive R², Spearman correlation, paired group-bootstrap intervals and prespecified curve-fit R² sensitivity analyses.

## Reproducibility

The aggregate results, configurations and scripts are versioned. Raw datasets, row-level predictions and processed matrices remain local and Git-ignored.

To verify the published aggregates and run all workflow tests **without downloading data or reopening the holdout**:

```bash
git clone https://github.com/jennyfzhao/cancer-drug-response-prediction.git
cd cancer-drug-response-prediction
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-ml.txt -r requirements-eda.txt
python src/verify_results.py
python -m unittest discover -s tests
python src/summarize_final_results.py
```

Tested with Python 3.14.6 (Anaconda); exact package versions are in the requirements files. Figure regeneration uses only the six committed aggregate reports. The historical one-time holdout evaluator is intentionally guarded against accidental repetition.

**Full raw-data reproduction:** [Step-by-step reproduction guide](docs/reproduce.md).

## Repository structure

| Location | Content |
|---|---|
| [`src/`](src/) | Input audits, frozen split, exploratory analysis, modeling, locked evaluation and figure generation |
| [`config/`](config/) | Versioned cohort, feature and final evaluation protocols |
| [`tests/`](tests/) | Synthetic workflow tests |
| [`results/`](results/) | Aggregate reports, metrics and figures |
| [`docs/`](docs/) | [Experimental design](docs/experimental_design.md), [detailed study report](docs/study_report.md), [research log](docs/research_log.md) |
| [`data/`](data/) | Download and provenance instructions; no raw data tracked |

## Limitations and future directions

This is a retrospective in-vitro cell-line study, not a clinical response model. Aggregate feasibility/QC was inspected before the group split; the holdout is internal and partially characterized, not independent external validation. Four development lineages are absent from the holdout, and the group IDs do not establish donor independence. Bootstrap intervals condition on fixed predictions and omit model-refitting uncertainty. The sparse mutation panel and unequal block dimensions constrain interpretation, and neither expression associations nor mutation calls establish causal biomarkers.

Future work could assess transfer to a separately harmonized drug-screen dataset, held-out lineages, additional genomic features or nonlinear models under a new protocol. The completed holdout is not used for further model selection.

## References and attribution

- Corsello et al. (2020), *Nature Cancer*: [Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling](https://doi.org/10.1038/s43018-019-0018-6).
- [DepMap portal](https://depmap.org/portal/) — Public 26Q3 release, with source file checksums recorded in the study.
- [PRISM Repurposing dataset, 19Q4](https://doi.org/10.6084/m9.figshare.9393293.v4).
- [Reactome pathway database](https://reactome.org/) — pathway identifiers and links documented in the [panel configuration](config/e03a_pathway_modules.json).

See [data provenance](data/README.md) for download and data-use considerations. The repository does not distribute the source datasets. Consult the original providers' terms before reuse or redistribution.
