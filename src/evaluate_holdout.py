"""Step 14B: explicitly authorized, one-time evaluation of locked final models.

Do not execute --evaluate-frozen-holdout until the protocol has been reviewed.
Prediction generation takes a label-free holdout roster; labels are read only
after predictions are persisted locally.
"""
import argparse
import csv
import json
import math
import statistics
from collections import defaultdict

import numpy as np
from threadpoolctl import threadpool_limits

from audit_inputs import ROOT, FILES, manifest
from audit_screens import load_screen_rows, PREFERRED
from explore_response import read_rows, ID_FIELDS
from run_baselines import metrics, paired_bootstrap
from run_expression import ridge_predict
from run_mutations import MODELS as MUT_MODELS
from lock_final_protocol import (COHORT_DIR, LOCK_PATH, load_json, read_development,
                                 load_feature_blocks, families, protocol_hashes,
                                 source_checks, subset_indices)

OUT=ROOT/"results/final"
LOCAL=COHORT_DIR/"final_v1"


def baseline_predictions(rows,train,test):
    y=statistics.mean(rows[i]["auc"] for i in train)
    by=defaultdict(list)
    for i in train:
        by[rows[i]["lineage"]].append(rows[i]["auc"])
    means={k:statistics.mean(v) for k,v in by.items()}
    return {rows[i]["ModelID"]:{"mean":y,"lineage":means.get(rows[i]["lineage"],y),
            "lineage_fallback":rows[i]["lineage"] not in means}
            for i in test}


def predict_all(rows,blocks,locked,n_dev):
    """Predict for all label-free holdout profiles before any outcomes are used."""
    if any(r["split"]!="development" for r in rows[:n_dev]) or any(
            r["split"]!="holdout" or "auc" in r or "curve_r2" in r for r in rows[n_dev:]):
        raise ValueError("Holdout prediction requires a label-free holdout roster")
    dev=rows[:n_dev]
    tests=list(range(n_dev,len(rows)))
    if {r["PatientID"] for r in dev}&{rows[i]["PatientID"] for i in tests}:
        raise ValueError("Patient/sample ID overlap")
    complete=set(blocks["complete_mutation"])
    if not set(range(n_dev))<=complete:
        raise ValueError("Incomplete development mutation features")
    predictions={}
    with threadpool_limits(limits=1):
        for cohort,experiment in locked["experiments"].items():
            train=subset_indices(dev,experiment["minimum_curve_r2"])
            if len(train)!=experiment["development_models"]:
                raise ValueError("Final development subset count changed")
            pp=baseline_predictions(rows,train,tests)
            for names,x,prepare,cfg in families(blocks):
                test=[i for i in tests if i in complete] if names==MUT_MODELS else tests
                if not test:
                    continue
                prep,_=prepare(x,rows,train,test,cfg)
                for name in names:
                    p=ridge_predict(prep[name],experiment["models"][name]["alpha"])
                    for i,value in zip(test,p):
                        if not math.isfinite(float(value)):
                            raise ValueError("Nonfinite prediction")
                        pp[rows[i]["ModelID"]][name]=float(value)
            predictions[cohort]=pp
    return predictions


def validate_holdout(labels,roster):
    expected={r["ModelID"]:tuple(r[k] for k in ID_FIELDS) for r in roster}
    actual={r["ModelID"]:tuple(r[k] for k in ID_FIELDS) for r in labels}
    if len(labels)!=len(actual) or expected!=actual:
        raise ValueError("Holdout labels do not match frozen assignments")
    clean={}
    for r in labels:
        y=float(r["auc"])
        q=float(r["curve_r2"]) if r["curve_r2"].strip() else None
        if not math.isfinite(y) or not 0<=y<=1 or (q is not None and not math.isfinite(q)):
            raise ValueError("Unexpected holdout label")
        clean[r["ModelID"]]={**r,"auc":y,"curve_r2":q}
    return clean


def paired_result(labels,pp,ids,comparator,model):
    pairs=[{"PatientID":labels[i]["PatientID"],"auc":labels[i]["auc"],
            "mean":pp[i][comparator],"lineage_prediction":pp[i][model]} for i in ids]
    y=[labels[i]["auc"] for i in ids]
    a=metrics(y,[pp[i][comparator] for i in ids])
    b=metrics(y,[pp[i][model] for i in ids])
    return {"n":len(ids),"comparator":comparator,"model":model,
            "comparator_metrics":a,"model_metrics":b,
            "rmse_improvement":a["rmse"]-b["rmse"],"mae_improvement":a["mae"]-b["mae"],
            "conditional_paired_bootstrap":paired_bootstrap(pairs)}


def score_predictions(labels,predictions,locked):
    protocol=locked["protocol"]
    models=["mean","lineage","expression","lineage_plus_expression","modules","lineage_plus_modules",
            "mutation","lineage_plus_mutation","expression_plus_mutation","lineage_plus_expression_plus_mutation"]
    report={}
    for cohort,experiment in locked["experiments"].items():
        pp=predictions[cohort]
        if set(pp)!=set(labels):
            raise ValueError("Prediction roster differs from holdout labels")
        cutoff=experiment["minimum_curve_r2"]
        ids=sorted(i for i,r in labels.items() if cutoff is None or
                   (r["curve_r2"] is not None and r["curve_r2"]>=cutoff))
        if not ids:
            report[cohort]={"n":0,"metrics":{},"comparisons":{}}
            continue
        scores={}
        outside={}
        for m in models:
            matched=[i for i in ids if m in pp[i]]
            if matched:
                scores[m]=metrics([labels[i]["auc"] for i in matched],[pp[i][m] for i in matched])
                outside[m]=sum(not 0<=pp[i][m]<=1 for i in matched)
        comparison_specs=[("primary_expression_vs_lineage","lineage","expression"),
                          ("lineage_plus_modules_vs_lineage","lineage","lineage_plus_modules"),
                          ("expression_plus_mutation_vs_expression","expression","expression_plus_mutation"),
                          ("lineage_plus_expression_plus_mutation_vs_lineage_plus_expression",
                           "lineage_plus_expression","lineage_plus_expression_plus_mutation")]
        comparisons={}
        for key,base,m in comparison_specs:
            matched=[i for i in ids if base in pp[i] and m in pp[i]]
            if matched:
                comparisons[key]=paired_result(labels,pp,matched,base,m)
        mutation_ids=[i for i in ids if all(m in pp[i] for m in MUT_MODELS)]
        matched_metrics={m:metrics([labels[i]["auc"] for i in mutation_ids],
                                    [pp[i][m] for i in mutation_ids])
                         for m in models} if mutation_ids else {}
        report[cohort]={"n":len(ids),"groups":len({labels[i]["PatientID"] for i in ids}),
                        "lineages":len({labels[i]["lineage"] for i in ids}),"metrics":scores,
                        "unseen_lineage_fallback_n":sum(bool(pp[i].get("lineage_fallback",False)) for i in ids),
                        "mutation_complete_n":len(mutation_ids),"mutation_matched_metrics":matched_metrics,
                        "predictions_outside_0_1":outside,"comparisons":comparisons}
    return report


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--evaluate-frozen-holdout",action="store_true",
                        help="Explicitly open the locked holdout labels after writing predictions")
    args=parser.parse_args()
    if not args.evaluate_frozen_holdout:
        parser.error("Step 14B requires explicit --evaluate-frozen-holdout")
    locked=load_json(LOCK_PATH)
    if locked["provenance_sha256"]!=protocol_hashes() or locked["sources"]!=source_checks():
        raise ValueError("Final lock provenance changed")
    if locked["dependency_versions"]!={"numpy":np.__version__,"scikit_learn":__import__("sklearn").__version__}:
        raise ValueError("Final dependencies differ from lock")
    if (OUT/"holdout_v1.json").exists() or (LOCAL/"labels_opened.marker").exists():
        raise ValueError("Holdout evaluation already executed/started; do not reroll or retune")
    dev,assignments,dhash,split=read_development()
    if dhash!=locked["development_sha256"]:
        raise ValueError("Development file differs from final lock")
    roster=[r for r in assignments if r["split"]=="holdout"]
    if len(roster)!=locked["holdout_assignment_count"]:
        raise ValueError("Holdout roster differs from final lock")
    if manifest(ROOT/FILES["response"])!=split["input_manifest"]["response"]:
        raise ValueError("Original response source hash changed")
    rows=dev+roster
    blocks=load_feature_blocks(rows)
    predictions=predict_all(rows,blocks,locked,len(dev))
    LOCAL.mkdir(parents=True,exist_ok=True)
    for cohort,pp in predictions.items():
        (LOCAL/f"{cohort}_predictions_before_labels.json").write_text(json.dumps(pp,indent=2,allow_nan=False)+"\n")
    # Irreversible evaluation point: all predictions above are fixed.
    (LOCAL/"labels_opened.marker").write_text("Predictions fixed before holdout label access.\n")
    labels=validate_holdout(read_rows(COHORT_DIR/"holdout.csv"),roster)
    source,_,_=load_screen_rows(ROOT/FILES["response"])
    for model,r in labels.items():
        original=source[PREFERRED][model]
        if r["auc"]!=original["auc"] or r["curve_r2"]!=original["r2"]:
            raise ValueError("Holdout label differs from original source")
    scored=score_predictions(labels,predictions,locked)
    report={"protocol":locked["protocol"],"assignment_sha256":locked["assignment_sha256"],
            "holdout_outcomes_read":True,"results":scored}
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"holdout_v1.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    fmt=lambda v:"undefined" if v is None else f"{v:.4f}"
    lines=["# Step 14B — Locked internal holdout evaluation","",
           "Predictions were fixed before accessing holdout labels. Models, alphas and evaluation comparisons were locked in step 14A. No holdout tuning.","",
           "| Cohort | Model | N | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |","|---|---|---:|---:|---:|---:|---:|"]
    for name,r in scored.items():
        for m,v in r["metrics"].items():
            lines.append(f"| {name} | {m} | {v['n']} | "+" | ".join(fmt(v[k]) for k in ("rmse","mae","r2","spearman"))+" |")
    lines+=["","## Matched comparisons",""]
    for name,r in scored.items():
        lines.append(f"### {name} (n={r['n']}; mutation complete n={r.get('mutation_complete_n',0)}; unseen-lineage fallback n={r.get('unseen_lineage_fallback_n',0)})")
        for key,c in r["comparisons"].items():
            b=c["conditional_paired_bootstrap"]
            interval=(f"[{b['rmse_improvement_95pct_percentile_interval'][0]:.4f}, {b['rmse_improvement_95pct_percentile_interval'][1]:.4f}]" if b else "unavailable")
            lines.append(f"- {key}: RMSE improvement {fmt(c['rmse_improvement'])}; conditional paired 95% interval {interval} (n={c['n']}).")
        lines.append("")
    lines+=["## Limitations","","Internal holdout, previously characterized through aggregate QC; no external validation or causal conclusions. Secondary comparisons are descriptive. Fixed-prediction bootstrap intervals condition on trained predictions; no model refitting uncertainty. Predictions outside the observed AUC range were not clipped. Mutation-matched comparator metrics and out-of-range counts are in JSON."]
    (OUT/"holdout_v1.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
