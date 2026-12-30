"""E03a: nested CV using fixed core-signaling expression modules."""
import csv
import hashlib
import json
import math
import re

import numpy as np
from threadpoolctl import threadpool_limits

from audit_inputs import ROOT, FILES, manifest
from explore_response import read_rows, validate_development
from run_expression import load_expression, center_features, evaluate

MODULE_MODELS = ("modules", "lineage_plus_modules")


def map_modules(genes, modules):
    symbols = {}
    for i,g in enumerate(genes):
        match = re.fullmatch(r"(.+) \((\d+)\)",g)
        if not match:
            raise ValueError("Unexpected gene ID format")
        symbols.setdefault(match.group(1),[]).append(i)
    result = {}
    seen = set()
    for name, names in modules.items():
        if len(names)!=len(set(names)) or not names or seen.intersection(names):
            raise ValueError("Gene panel has missing or overlapping definitions")
        seen.update(names)
        if any(len(symbols.get(g,[]))!=1 for g in names):
            raise ValueError(f"Unmapped or ambiguous module gene: {name}")
        result[name]=[symbols[g][0] for g in names]
    return result


def module_scores(train, validation, indices):
    """Mean of gene z-scores with training-only standardization and imputation."""
    if np.any(np.isinf(train)) or np.any(np.isinf(validation)):
        raise ValueError("Infinite input")
    if np.any(np.isfinite(train).mean(axis=0)<.8):
        raise ValueError("Insufficient training coverage for a fixed module gene")
    med=np.nanmedian(train,axis=0)
    train=np.where(np.isfinite(train),train,med)
    validation=np.where(np.isfinite(validation),validation,med)
    mean=train.mean(axis=0)
    sd=train.std(axis=0)
    stable=sd>=1e-12
    scale=np.where(stable,sd,1)
    ztrain=(train-mean)/scale
    zval=(validation-mean)/scale
    # A gene constant in training contributes zero for both sets.
    ztrain[:,~stable]=0
    zval[:,~stable]=0
    return (np.column_stack([ztrain[:,ix].mean(axis=1) for ix in indices]),
            np.column_stack([zval[:,ix].mean(axis=1) for ix in indices]))


def make_prepare(indices):
    def prepare(x,rows,train,val,cfg):
        if {rows[i]["PatientID"] for i in train} & {rows[i]["PatientID"] for i in val}:
            raise ValueError("Patient/sample group leakage")
        a,b=module_scores(x[train],x[val],indices)
        y=np.array([rows[i]["auc"] for i in train])
        ltrain=np.array([rows[i]["lineage"] for i in train])
        lval=np.array([rows[i]["lineage"] for i in val])
        return {m:center_features(a,b,y,ltrain,lval,m=="lineage_plus_modules")
                for m in MODULE_MODELS},range(len(indices))
    return prepare


def main():
    cfg=json.loads((ROOT/"config/e03a_pathway_modules.json").read_text())
    lock=json.loads((ROOT/"results/audit/split_v1.json").read_text())
    baseline=json.loads((ROOT/"results/baselines/e01_baselines.json").read_text())
    expression=json.loads((ROOT/"results/expression/e02a_expression.json").read_text())
    processed=ROOT/"data/processed/cohort_v1"
    a,d=processed/"assignments.csv",processed/"development.csv"
    ah,dh=hashlib.sha256(a.read_bytes()).hexdigest(),hashlib.sha256(d.read_bytes()).hexdigest()
    if ah!=lock["assignment_sha256"] or ah!=expression["assignment_sha256"] or dh!=expression["development_sha256"]:
        raise ValueError("Frozen development data differ from E02a")
    if cfg["score"]!="mean_of_training_gene_z_scores" or cfg["clip_predictions"] or cfg["outer_folds"]!=lock["config"]["development_cv_folds"]:
        raise ValueError("Unsupported module protocol")
    rows=validate_development(read_rows(d),read_rows(a))
    if len(rows)!=lock["development"]["models"]:
        raise ValueError("Unexpected development count")
    path=ROOT/FILES["expression"]
    if manifest(path)!=lock["input_manifest"]["expression"]:
        raise ValueError("Expression source differs from audited release")
    full,genes=load_expression(path,[r["ModelID"] for r in rows])
    mapped=map_modules(genes,cfg["modules"])
    chosen=[i for group in mapped.values() for i in group]
    x=full[:,chosen]
    del full
    position={orig:k for k,orig in enumerate(chosen)}
    indices=[[position[i] for i in v] for v in mapped.values()]
    prepare=make_prepare(indices)
    out_local=processed/"e03a"
    out_local.mkdir(parents=True,exist_ok=True)
    results={}
    with threadpool_limits(limits=1):
        for name,cutoff in [("primary",None)]+[(f"curve_r2_ge_{v:g}",v)
                                               for v in lock["config"]["sensitivity_minimum_curve_r2"]]:
            print(f"Running module nested CV: {name}",flush=True)
            result,pred=evaluate(x,rows,cfg,cutoff,prepare,MODULE_MODELS)
            for m in ("mean","lineage"):
                for k in ("rmse","mae","r2","spearman"):
                    if not math.isclose(result["pooled_metrics"][m][k],
                                        baseline["experiments"][name]["pooled_metrics"][m][k],abs_tol=1e-12):
                        raise ValueError("E01 baseline mismatch")
            # Feature count is fixed at five modules; do not call them selected genes.
            for f in result["folds"]:
                f["module_count"]=f.pop("selected_gene_count")
            result.pop("gene_selection_outer_fold_frequency")
            results[name]=result
            with (out_local/f"{name}_oof.csv").open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(pred[0]),lineterminator="\n")
                w.writeheader()
                w.writerows(sorted(pred,key=lambda r:r["ModelID"]))
    report={"experiment":"E03a","partition":"development_only","config":cfg,
            "assignment_sha256":ah,"development_sha256":dh,
            "mapped_gene_headers":{k:[genes[i] for i in v] for k,v in mapped.items()},
            "gene_count":len(chosen),"module_count":len(indices),
            "missing_panel_entries":int(np.isnan(x).sum()),"experiments":results}
    out=ROOT/"results/pathways"
    out.mkdir(parents=True,exist_ok=True)
    (out/"e03a_modules.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    fmt=lambda v:"undefined" if v is None else f"{v:.4f}"
    lines=["# E03a — Core signaling-component expression modules","",
           f"Development only: {len(rows)} models, {len(chosen)} uniquely mapped genes, {len(indices)} modules. Missing panel entries: {report['missing_panel_entries']}. No holdout profiles or labels used.","",
           "The gene panel is a manually defined, Reactome-informed set of core signaling components fixed before this experiment; it is not a complete Reactome pathway gene set or a validated activity signature. Each score is the mean of gene expression z-scores computed with training-fold means and standard deviations. Regulatory and effector modules are separate; no sign is imposed. Ridge uses the same nested group CV and alpha grid as E02a. Lineage-adjusted modules use training-lineage centering, not penalized one-hot lineage indicators.","",
           "## Module definitions","","| Module | Mapped gene symbols |","|---|---|"]
    for k,v in cfg["modules"].items():
        lines.append(f"| {k} | {', '.join(v)} |")
    lines+=["","## Pooled outer out-of-fold metrics","","| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |","|---|---:|---|---:|---:|---:|---:|"]
    for name,r in results.items():
        all_models={**r["pooled_metrics"],"expression_E02a":expression["experiments"][name]["pooled_metrics"]["expression"]}
        for m,v in all_models.items():
            lines.append(f"| {name} | {v['n']} | {m} | "+" | ".join(fmt(v[k]) for k in ("rmse","mae","r2","spearman"))+" |")
    primary=results["primary"]
    lines+=["","## Increment compared with lineage alone",""]
    for m in MODULE_MODELS:
        boot=primary["conditional_paired_bootstrap"][m]
        lo,hi=boot["rmse_improvement_95pct_percentile_interval"]
        lines.append(f"- {m}: RMSE improvement {fmt(primary['improvement_over_lineage_rmse'][m])}; conditional paired group-bootstrap 95% interval [{lo:.4f}, {hi:.4f}].")
    lines+=["","## Interpretation","",
            "The lineage-plus-modules model has a modestly lower primary RMSE than lineage alone; the modules-only model is weaker. The wider E02a gene-expression model has the lowest RMSE. On the stricter curve-fit subset the module increment over lineage is negligible. A compact, hand-defined representation trades predictive information for a simpler biological interpretation; these results motivate testing mutation information without claiming the module scores are measurements of pathway activation.",
            "","## Limitations","",
            "Core component mRNA abundance does not measure protein phosphorylation, mutation state or signaling activity. These hand-defined low-dimensional modules are a simplified biologically motivated comparator, not a replacement for published signatures. Foldwise training-only scaling prevents feature leakage. Negative regulators are not interpreted as pathway activation. Performance is nested internal development CV; fixed-OOF bootstrap intervals do not capture complete retraining uncertainty. Mutation features are pending the version-matched genotyped matrices.","","## References",""]
    for source in cfg["sources"]:
        lines.append(f"- [{source['name']}]({source['url']}) ({source['stable_id']})")
    (out/"e03a_modules.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
