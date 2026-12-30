# Pathway-informed prediction of cancer drug response

**Author:** Jenny Zhao  
**Status:** Phase 0 — data acquisition and feasibility audit

## Research question
Can basal gene expression, oncogenic alterations and pathway-level features explain variation in cancer cell-line sensitivity to MEK inhibition beyond tissue of origin?

The initial compound is **trametinib**. MAPK and PI3K–AKT–mTOR are the prespecified pathways of interest. Results are not yet available; this is a hypothesis-driven research project.

## Workflow

```mermaid
flowchart TD
 A["DepMap 26Q3: model metadata + expression"] --> D["Audit model identifiers and overlap"]
 B["PRISM 19Q4: fitted dose response"] --> D
 D --> E{"Adequate coverage?"}
 E -->|Yes| F["Profile response by lineage"]
 E -->|No| G["Revise cohort or screen; log decision"]
 F --> H["Baseline and molecular feature ablations"]
 H --> I["Pathway scores and nonlinear models"]
 I --> J["Held-out lineages and independent screen"]
 J --> K["Interpretation and limitations"]
```

## Research roadmap

| Phase | Question | Status |
|---|---|---|
| 0 | Do the inputs provide sufficient overlapping models? | In progress |
| 1 | How does response vary by lineage? | Planned |
| 2 | Do mutation and expression features improve a baseline? | Planned |
| 3 | Do pathway features explain additional variability? | Planned |
| 4 | Are nonlinear/interacting features useful? | Planned |
| 5 | Do predictions generalize to new lineages and a separate screen? | Planned |

## Reproduce phase 0

See [data acquisition](data/README.md), [experimental design](docs/experimental_design.md), and [research log](docs/research_log.md). From the repository root, after downloading the three required CSV files:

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
 F --> G["Next: curve fit QC and cancer-model eligibility"]
```

The recommended redo has sufficient preliminary coverage, but the cohort is not yet finalized. See [feasibility](results/audit/feasibility.md), [screen comparison](results/audit/screen_comparison.md), and the [research log](docs/research_log.md). Reproduce both audits with:

```bash
python3 src/audit_inputs.py
python3 src/audit_screens.py
```
