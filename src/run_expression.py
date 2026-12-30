"""E02a: nested group-disjoint ridge prediction using basal RNA expression.

All feature selection, imputation, scaling and lineage centering use only the
relevant training fold. The holdout labels and profiles are not used.
"""
import csv
import hashlib
import json
import math
import re
from collections import Counter

import numpy as np
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits
import sklearn

from audit_inputs import ROOT, FILES, manifest
from explore_response import read_rows, validate_development
from run_baselines import fit_predict, metrics, paired_bootstrap

MODELS = ("expression", "lineage_plus_expression")
META = ["", "SequencingID", "ModelConditionID", "ModelID",
        "IsDefaultEntryForMC", "IsDefaultEntryForModel"]


def load_expression(path, model_ids):
    """Select exactly one representative profile for each requested ID."""
    wanted = set(model_ids)
    found = {}
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        header = next(reader)
        if header[:6] != META:
            raise ValueError("Unexpected expression metadata header")
        genes = header[6:]
        if not genes or len(set(genes)) != len(genes) or any(
                not re.fullmatch(r".+ \(\d+\)", gene) for gene in genes):
            raise ValueError("Unexpected or duplicate gene headers")
        for row in reader:
            if len(row) != len(header):
                raise ValueError("Malformed expression row")
            if row[3] not in wanted or row[5].strip().casefold() not in {"true","1","yes","1.0"}:
                continue
            if row[3] in found:
                raise ValueError("Duplicate default expression profile")
            vals = np.array([np.nan if v.strip().casefold() in {"","na","nan"} else float(v)
                             for v in row[6:]], dtype=np.float64)
            if np.isinf(vals).any() or np.any(vals[np.isfinite(vals)] < 0):
                raise ValueError("Unexpected expression value")
            found[row[3]] = vals
    if found.keys() != wanted:
        raise ValueError("Missing requested default expression profile")
    return np.stack([found[i] for i in model_ids]), genes


def select_impute(x_train, x_val, max_genes, min_observed):
    """Training-only finite-coverage and variance screen; median imputation."""
    observed = np.isfinite(x_train).mean(axis=0)
    eligible = np.flatnonzero(observed >= min_observed)
    if len(eligible) == 0:
        raise ValueError("No genes meet training coverage")
    variances = np.nanvar(x_train[:, eligible], axis=0)
    positive = variances > 0
    eligible, variances = eligible[positive], variances[positive]
    if len(eligible) == 0:
        raise ValueError("No variable genes in training")
    # Stable secondary ordering by original column index.
    chosen = eligible[np.lexsort((eligible, -variances))[:max_genes]]
    train, val = x_train[:, chosen].copy(), x_val[:, chosen].copy()
    med = np.nanmedian(train, axis=0)
    train = np.where(np.isfinite(train), train, med)
    val = np.where(np.isfinite(val), val, med)
    return train, val, chosen


def center_features(train, val, y, ltrain, lval, adjusted):
    """Center X and y by train means, globally or within lineage.

    With lineage adjustment this is ridge with unpenalized lineage-specific
    intercepts for seen lineages. Unknown lineage uses global training means.
    """
    global_x, global_y = train.mean(axis=0), y.mean()
    cx, cy, vx, vy = (np.broadcast_to(global_x, train.shape).copy(),
                     np.full(len(train),global_y), np.broadcast_to(global_x,val.shape).copy(),
                     np.full(len(val),global_y))
    if adjusted:
        for lineage in np.unique(ltrain):
            mask = ltrain == lineage
            mx, my = train[mask].mean(axis=0), y[mask].mean()
            cx[mask], cy[mask] = mx, my
            mask_val = lval == lineage
            vx[mask_val], vy[mask_val] = mx, my
    z_train, z_val = train-cx, val-vx
    sd = z_train.std(axis=0)
    sd[sd < 1e-12] = 1
    return z_train/sd, z_val/sd, y-cy, vy


def prepare_fold(x, rows, train, val, cfg):
    if {rows[i]["PatientID"] for i in train} & {rows[i]["PatientID"] for i in val}:
        raise ValueError("Patient/sample group leakage")
    a,b,genes = select_impute(x[train], x[val], cfg["max_genes"],
                              cfg["minimum_training_observed_fraction"])
    y = np.array([rows[i]["auc"] for i in train])
    ltrain = np.array([rows[i]["lineage"] for i in train])
    lval = np.array([rows[i]["lineage"] for i in val])
    return {name: center_features(a,b,y,ltrain,lval,name=="lineage_plus_expression")
            for name in MODELS}, genes


def ridge_predict(prepared, alpha):
    xtrain,xval,ytrain,offset = prepared
    model = Ridge(alpha=alpha, fit_intercept=False, solver="cholesky")
    model.fit(xtrain,ytrain)
    return model.predict(xval)+offset


def tune_alphas(x, rows, outer_train, cfg, prepare=prepare_fold, model_names=MODELS):
    """Inner validation uses the remaining fixed outer folds unchanged."""
    folds = sorted({int(rows[i]["cv_fold"]) for i in outer_train})
    if len(folds) != cfg["outer_folds"]-1:
        raise ValueError("Unexpected number of inner folds")
    grid = cfg["alpha_grid"]
    sums = {m:{a:0.0 for a in grid} for m in model_names}
    total = 0
    for fold in folds:
        train = [i for i in outer_train if int(rows[i]["cv_fold"]) != fold]
        val = [i for i in outer_train if int(rows[i]["cv_fold"]) == fold]
        prepared, _ = prepare(x,rows,train,val,cfg)
        y = np.array([rows[i]["auc"] for i in val])
        total += len(val)
        for name in model_names:
            for alpha in grid:
                pred = ridge_predict(prepared[name],alpha)
                sums[name][alpha] += float(np.sum((y-pred)**2))
    scores = {m:{str(a):math.sqrt(v/total) for a,v in d.items()} for m,d in sums.items()}
    best = {m:min(grid,key=lambda a:(sums[m][a],-a)) for m in model_names}
    return best,scores


def evaluate(x, rows, cfg, cutoff, prepare=prepare_fold, model_names=MODELS):
    available = [i for i,r in enumerate(rows) if cutoff is None or
                 (r["curve_r2"] is not None and r["curve_r2"]>=cutoff)]
    folds = range(cfg["outer_folds"])
    if {int(rows[i]["cv_fold"]) for i in available} != set(folds):
        raise ValueError("Sensitivity subset lacks an outer fold")
    predictions, reports, selected_counts = [], [], Counter()
    for fold in folds:
        train = [i for i in available if int(rows[i]["cv_fold"]) != fold]
        val = [i for i in available if int(rows[i]["cv_fold"]) == fold]
        best,scores = tune_alphas(x,rows,train,cfg,prepare,model_names)
        prepared,selected = prepare(x,rows,train,val,cfg)
        selected_counts.update(int(v) for v in selected)
        baseline = fit_predict([rows[i] for i in train],[rows[i] for i in val])
        pred = {m:ridge_predict(prepared[m],best[m]) for m in model_names}
        for j,i in enumerate(val):
            predictions.append({**baseline[j], **{m:float(pred[m][j]) for m in model_names}})
        y = [rows[i]["auc"] for i in val]
        reports.append({"fold":fold,"train_n":len(train),"validation_n":len(val),
                        "selected_gene_count":len(selected),"alpha":best,"inner_rmse":scores,
                        "metrics":{m:metrics(y,[float(v) for v in pred[m]]) for m in model_names}})
    if len(predictions)!=len(available) or len({r["ModelID"] for r in predictions})!=len(available):
        raise ValueError("Incomplete or repeated OOF predictions")
    y = [r["auc"] for r in predictions]
    columns = {"mean":"mean","lineage":"lineage_prediction", **{m:m for m in model_names}}
    pooled = {m:metrics(y,[r[k] for r in predictions]) for m,k in columns.items()}
    improvement = {m:pooled["lineage"]["rmse"]-pooled[m]["rmse"] for m in model_names}
    uncertainty = {}
    for m in model_names:
        paired = [{"PatientID":r["PatientID"],"auc":r["auc"],"mean":r["lineage_prediction"],
                   "lineage_prediction":r[m]} for r in predictions]
        uncertainty[m] = paired_bootstrap(paired)
    return {"minimum_curve_r2":cutoff,"models":len(available),
            "groups":len({rows[i]["PatientID"] for i in available}),
            "pooled_metrics":pooled,"improvement_over_lineage_rmse":improvement,
            "conditional_paired_bootstrap":uncertainty,"folds":reports,
            "gene_selection_outer_fold_frequency":dict(Counter(selected_counts.values())),
            "predictions_outside_0_1":{m:sum(not 0<=r[m]<=1 for r in predictions) for m in model_names}},predictions


def main():
    cfg = json.loads((ROOT/"config/e02_expression.json").read_text())
    expected_protocol = {"experiment":"E02a", "cohort_version":"v1",
                         "gene_selection":"highest_training_variance",
                         "inner_folds":"remaining_four_frozen_folds", "tuning_metric":"pooled_inner_RMSE",
                         "clip_predictions":False}
    if any(cfg[k]!=v for k,v in expected_protocol.items()):
        raise ValueError("Unsupported expression protocol; version any methodological change")
    if cfg["max_genes"]<1 or not 0<cfg["minimum_training_observed_fraction"]<=1 or not cfg["alpha_grid"] or any(a<=0 for a in cfg["alpha_grid"]):
        raise ValueError("Invalid expression model configuration")
    lock = json.loads((ROOT/"results/audit/split_v1.json").read_text())
    base = json.loads((ROOT/"results/baselines/e01_baselines.json").read_text())
    processed = ROOT/"data/processed/cohort_v1"
    a_path,d_path = processed/"assignments.csv",processed/"development.csv"
    if hashlib.sha256(a_path.read_bytes()).hexdigest()!=lock["assignment_sha256"]:
        raise ValueError("Frozen assignments checksum mismatch")
    dev_hash = hashlib.sha256(d_path.read_bytes()).hexdigest()
    if dev_hash!=base["development_sha256"] or base["assignment_sha256"]!=lock["assignment_sha256"]:
        raise ValueError("Development data differ from E01")
    rows = validate_development(read_rows(d_path),read_rows(a_path))
    if len(rows)!=lock["development"]["models"] or cfg["outer_folds"]!=lock["config"]["development_cv_folds"]:
        raise ValueError("Unexpected development count or fold count")
    expression_path = ROOT/FILES["expression"]
    if manifest(expression_path)!=lock["input_manifest"]["expression"]:
        raise ValueError("Expression input differs from audited release")
    x,genes = load_expression(expression_path,[r["ModelID"] for r in rows])
    out_local = processed/"e02a"
    out_local.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out_local/"development_expression.npz",expression=x,
                        genes=np.array(genes),model_ids=np.array([r["ModelID"] for r in rows]))
    results = {}
    with threadpool_limits(limits=1):
        for name,cutoff in [("primary",None)]+[(f"curve_r2_ge_{v:g}",v)
                                               for v in lock["config"]["sensitivity_minimum_curve_r2"]]:
            print(f"Running nested CV: {name}",flush=True)
            result,pred = evaluate(x,rows,cfg,cutoff)
            for model in ("mean","lineage"):
                for k in ("rmse","mae","r2","spearman"):
                    if not math.isclose(result["pooled_metrics"][model][k],
                                        base["experiments"][name]["pooled_metrics"][model][k],abs_tol=1e-12):
                        raise ValueError("Baseline metrics do not match E01")
            results[name] = result
            with (out_local/f"{name}_oof.csv").open("w",newline="") as f:
                writer=csv.DictWriter(f,fieldnames=list(pred[0]),lineterminator="\n")
                writer.writeheader()
                writer.writerows(sorted(pred,key=lambda r:r["ModelID"]))
    report={"experiment":"E02a","partition":"development_only","config":cfg,
            "assignment_sha256":lock["assignment_sha256"],"development_sha256":dev_hash,
            "input_gene_count":len(genes),"expression_models":len(rows),
            "missing_expression_entries":int(np.isnan(x).sum()),
            "numpy_version":np.__version__,"scikit_learn_version":sklearn.__version__,
            "experiments":results}
    out=ROOT/"results/expression"
    out.mkdir(parents=True,exist_ok=True)
    (out/"e02a_expression.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    fmt=lambda v:"undefined" if v is None else f"{v:.4f}"
    lines=["# E02a — Ridge regression with basal gene expression","",
           f"Development only: {len(rows)} models × {len(genes):,} protein-coding genes. Missing expression entries: {report['missing_expression_entries']}. Holdout labels and profiles were not used.","",
           "Top 1,000 variable genes (or fewer if insufficient eligible) selected within every training fold; ≥80% observed in training, median imputation and scaling fitted on training only. Expression-only ridge uses global training means. Lineage-plus-expression ridge removes training-lineage means from expression and response, fits residuals, and adds the lineage response mean back to predictions (global means for unseen lineages). This estimates incremental within-lineage expression signal with unpenalized lineage-specific intercepts. No prediction clipping.","",
           "Nested CV: five frozen outer development folds; remaining four serve as inner folds for pooled RMSE tuning of ridge alpha. Refit the selected alpha on the outer training fold only. Baselines match E01.","",
           "## Pooled outer out-of-fold performance","",
           "| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |","|---|---:|---|---:|---:|---:|---:|"]
    for name,result in results.items():
        for m,v in result["pooled_metrics"].items():
            lines.append(f"| {name} | {v['n']} | {m} | "+" | ".join(fmt(v[k]) for k in ("rmse","mae","r2","spearman"))+" |")
    primary=results["primary"]
    lines+=["","## Increment over lineage baseline",""]
    for m in MODELS:
        boot=primary["conditional_paired_bootstrap"][m]
        lo,hi=boot["rmse_improvement_95pct_percentile_interval"]
        lines.append(f"- {m}: RMSE improvement {fmt(primary['improvement_over_lineage_rmse'][m])}; conditional paired group-bootstrap 95% interval [{lo:.4f}, {hi:.4f}].")
    lines+=["","Positive improvement indicates lower error. Intervals resample fixed OOF errors (2,000 reps), not complete retraining uncertainty.","",
            "## Primary outer-fold tuning","",
            "| Fold | Selected genes | Expression alpha | Lineage + expression alpha | Expression RMSE | Lineage + expression RMSE |",
            "|---:|---:|---:|---:|---:|---:|"]
    for f in primary["folds"]:
        lines.append(f"| {f['fold']} | {f['selected_gene_count']} | {f['alpha']['expression']:g} | {f['alpha']['lineage_plus_expression']:g} | {fmt(f['metrics']['expression']['rmse'])} | {fmt(f['metrics']['lineage_plus_expression']['rmse'])} |")
    lines+=["","## Interpretation","",
            "Both molecular predictors reduce primary RMSE relative to the lineage-only baseline; the expression-only model has the lowest observed RMSE. The lineage-adjusted model beating lineage alone suggests additional within-lineage expression information, but the expression-only model may also learn tissue context. Do not claim that gene expression is independent of lineage or that it identifies causal biomarkers. The same direction of RMSE improvement over lineage is observed in the two prespecified curve-quality subsets.",
            "","## Limitations","",
            "High-dimensional RNA expression, limited models and lineage imbalance constrain inference. These are nested internal CV estimates, not holdout/external performance or causal biomarkers. Ridge coefficients are not mechanistic validation. Some unconstrained predictions can fall outside the observed AUC range; counts are in JSON. Curve-quality sensitivity cohorts use the same fold assignments but different training and validation populations. Local feature matrices and row-level predictions are Git-ignored."]
    (out/"e02a_expression.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
