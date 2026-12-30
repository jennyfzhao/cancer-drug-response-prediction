"""Step 14A: lock model families, final tuning and source/code provenance without holdout access."""
import hashlib
import json
from pathlib import Path

import numpy as np
import sklearn
from threadpoolctl import threadpool_limits

from audit_inputs import ROOT, FILES, manifest
from explore_response import read_rows, validate_development
from run_expression import load_expression, prepare_fold, ridge_predict, MODELS as EXPR_MODELS
from run_pathway_modules import map_modules, make_prepare as module_prepare, MODULE_MODELS
from run_mutations import FILES_MUT, read_profiles, load_mutation_matrix, mutation_features, make_prepare as mutation_prepare, MODELS as MUT_MODELS

COHORT_DIR = ROOT/"data/processed/cohort_v1"
LOCK_PATH = ROOT/"results/final/final_protocol_v1.json"
PROTOCOL_PATH = ROOT/"config/final_evaluation_v1.json"
CODE_PATHS = ["src/lock_final_protocol.py","src/evaluate_holdout.py","src/run_expression.py",
              "src/run_mutations.py","src/run_pathway_modules.py","src/run_baselines.py",
              "src/explore_response.py","src/audit_inputs.py","src/audit_screens.py","src/audit_cohort.py"]
PROVENANCE_PATHS = ["config/cohort_v1.json","config/e02_expression.json","config/e03a_pathway_modules.json",
                    "config/e03b_mutations.json","config/final_evaluation_v1.json","requirements-ml.txt",
                    "results/audit/split_v1.json","results/baselines/e01_baselines.json",
                    "results/expression/e02a_expression.json","results/pathways/e03a_modules.json",
                    "results/mutations/e03b_mutations.json"]


def load_json(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_checks():
    split=load_json(ROOT/"results/audit/split_v1.json")
    mut=load_json(ROOT/"results/mutations/e03b_mutations.json")
    expression=manifest(ROOT/FILES["expression"])
    sources={k:manifest(v) for k,v in FILES_MUT.items()}
    if expression!=split["input_manifest"]["expression"] or sources!=mut["mutation_input_manifest"]:
        raise ValueError("Frozen expression or mutation input hashes changed")
    return {"expression":expression,"mutation":sources}


def read_development():
    split=load_json(ROOT/"results/audit/split_v1.json")
    exp=load_json(ROOT/"results/expression/e02a_expression.json")
    a,d=COHORT_DIR/"assignments.csv",COHORT_DIR/"development.csv"
    if sha(a)!=split["assignment_sha256"] or sha(d)!=exp["development_sha256"]:
        raise ValueError("Frozen roster or development labels changed")
    assignments=read_rows(a)
    rows=validate_development(read_rows(d),assignments)
    if len(rows)!=split["development"]["models"]:
        raise ValueError("Unexpected development count")
    return rows,assignments,sha(d),split


def load_feature_blocks(rows):
    """Load requested IDs only. Caller chooses development or explicit evaluation roster."""
    ids=[r["ModelID"] for r in rows]
    if len(ids)!=len(set(ids)):
        raise ValueError("Duplicate model IDs in feature roster")
    x,genes=load_expression(ROOT/FILES["expression"],ids)
    mod_cfg=load_json(ROOT/"config/e03a_pathway_modules.json")
    mapped=map_modules(genes,mod_cfg["modules"])
    chosen=[i for group in mapped.values() for i in group]
    pos={orig:k for k,orig in enumerate(chosen)}
    indices=[[pos[i] for i in group] for group in mapped.values()]
    panel=[genes[i] for i in chosen]
    profiles=read_profiles(FILES_MUT["profiles"],set(ids))
    hot,hs,hcov=load_mutation_matrix(FILES_MUT["hotspot"],ids,panel,profiles)
    dam,ds,dcov=load_mutation_matrix(FILES_MUT["damaging"],ids,panel,profiles)
    expected=load_json(ROOT/"results/mutations/e03b_mutations.json")["coverage"]
    for key,cov in [("hotspot",hcov),("damaging",dcov)]:
        if cov["mapped_panel_genes"]!=expected[key]["mapped_panel_genes"]:
            raise ValueError("Mutation feature order differs from prior experiment")
    # Aligned array: incomplete rows remain NaN, never coded as mutation-negative.
    n=len(hcov["mapped_panel_genes"])+len(dcov["mapped_panel_genes"])
    mutation=np.full((len(rows),n),np.nan)
    complete=[]
    for i,model in enumerate(ids):
        if model not in hot or model not in dam:
            continue
        if hs[model]!=ds[model]:
            raise ValueError("Hotspot and damaging sequencing profiles differ")
        joined=np.concatenate([hot[model],dam[model]])
        if np.isfinite(joined).all():
            mutation[i]=joined
            complete.append(i)
    return {"expression":x,"modules":x[:,chosen],"combined":np.column_stack([x,mutation]),
            "complete_mutation":complete,"module_indices":indices,"n_expression":len(genes)}


def families(blocks):
    return [
        (EXPR_MODELS,blocks["expression"],prepare_fold,load_json(ROOT/"config/e02_expression.json")),
        (MODULE_MODELS,blocks["modules"],module_prepare(blocks["module_indices"]),load_json(ROOT/"config/e03a_pathway_modules.json")),
        (MUT_MODELS,blocks["combined"],mutation_prepare(blocks["n_expression"]),load_json(ROOT/"config/e03b_mutations.json")),
    ]


def subset_indices(rows,cutoff):
    return [i for i,r in enumerate(rows) if cutoff is None or
            (r["curve_r2"] is not None and r["curve_r2"]>=cutoff)]


def final_tune(x,rows,available,cfg,prepare,models):
    """Five fixed development folds tune final alpha, without a holdout row."""
    folds=sorted({int(rows[i]["cv_fold"]) for i in available})
    if folds!=list(range(cfg["outer_folds"])) or any(rows[i]["split"]!="development" for i in available):
        raise ValueError("Final tuning roster must contain only all five development folds")
    grid=cfg["alpha_grid"]
    sse={m:{a:0.0 for a in grid} for m in models}
    total=0
    for fold in folds:
        train=[i for i in available if int(rows[i]["cv_fold"])!=fold]
        val=[i for i in available if int(rows[i]["cv_fold"])==fold]
        features,_=prepare(x,rows,train,val,cfg)
        y=np.array([rows[i]["auc"] for i in val])
        total+=len(val)
        for m in models:
            for a in grid:
                pred=ridge_predict(features[m],a)
                sse[m][a]+=float(np.sum((y-pred)**2))
    return {m:{"alpha":min(grid,key=lambda a:(sse[m][a],-a)),
               "tuning_rmse":{str(a):float(np.sqrt(v/total)) for a,v in sse[m].items()}}
            for m in models}


def protocol_hashes():
    return {p:sha(ROOT/p) for p in CODE_PATHS+PROVENANCE_PATHS}


def main():
    protocol=load_json(PROTOCOL_PATH)
    rows,assignments,dev_hash,split=read_development()
    sources=source_checks()
    if protocol["sensitivity_minimum_curve_r2"]!=split["config"]["sensitivity_minimum_curve_r2"]:
        raise ValueError("Final protocol changes frozen sensitivity thresholds")
    if protocol["prediction_clipping"] or protocol["primary_model"]!="expression" or protocol["primary_comparator"]!="lineage":
        raise ValueError("Unexpected final model protocol")
    hashes=protocol_hashes()
    if LOCK_PATH.exists():
        old=load_json(LOCK_PATH)
        if old["provenance_sha256"]!=hashes or old["sources"]!=sources or old["development_sha256"]!=dev_hash:
            raise ValueError("Final protocol already locked; version changes explicitly")
    blocks=load_feature_blocks(rows)
    if blocks["complete_mutation"]!=list(range(len(rows))):
        raise ValueError("Development mutation coverage differs from E03b")
    exps={}
    with threadpool_limits(limits=1):
        for name,cutoff in [("primary",None)]+[(f"curve_r2_ge_{v:g}",v) for v in protocol["sensitivity_minimum_curve_r2"]]:
            available=subset_indices(rows,cutoff)
            print(f"Final development tuning: {name} ({len(available)} models)",flush=True)
            models={}
            for names,x,prepare,cfg in families(blocks):
                models.update(final_tune(x,rows,available,cfg,prepare,names))
            exps[name]={"minimum_curve_r2":cutoff,"development_models":len(available),
                        "development_groups":len({rows[i]["PatientID"] for i in available}),
                        "models":models}
    report={"protocol":protocol,"assignment_sha256":split["assignment_sha256"],
            "development_sha256":dev_hash,"sources":sources,"provenance_sha256":hashes,
            "dependency_versions":{"numpy":np.__version__,"scikit_learn":sklearn.__version__},
            "holdout_assignment_count":sum(r["split"]=="holdout" for r in assignments),
            "holdout_outcomes_read":False,"experiments":exps}
    LOCK_PATH.parent.mkdir(parents=True,exist_ok=True)
    if LOCK_PATH.exists():
        old=load_json(LOCK_PATH)
        if old!=report:
            raise ValueError("Recomputed lock differs from saved version")
    LOCK_PATH.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    lines=["# Step 14A — Final model and evaluation protocol lock","",
           "Primary model: **expression-only ridge**. Primary comparator: **lineage mean**. Primary metric: RMSE. No holdout profiles or labels loaded by this step.","",
           protocol["selection_rationale"],"",
           "All previously evaluated model families are retained as secondary descriptive ablations. Choose final alpha using all five original development folds, pooled RMSE and a larger-alpha tie-break; these tuning scores are not unbiased model-performance estimates. During evaluation refit fixed-alpha models on the appropriate complete development subset before outcome access. No clipping, no holdout-based model selection.","",
           "## Final regularization parameters","","| Model | Primary | Curve R² ≥0 | Curve R² ≥0.5 |","|---|---:|---:|---:|"]
    for m in exps["primary"]["models"]:
        lines.append(f"| {m} | "+ " | ".join(f"{e['models'][m]['alpha']:g}" for e in exps.values())+" |")
    lines+=["","Mean and lineage baselines have no hyperparameters.","",
            "## Locked evaluation rules","",
            "- Report RMSE, MAE, predictive R² and Spearman on the fixed 88-model internal holdout. Compare expression vs lineage as the primary result; secondary comparisons are descriptive.",
            "- If mutation coverage is incomplete in holdout, evaluate mutation models on complete cases and recompute comparators on the identical cases, without changing training cohorts or the primary expression-only comparison.",
            "- For prespecified curve-quality sensitivities refit using corresponding development subsets and evaluate the corresponding holdout subsets. The same held-out labels are not used for tuning.",
            "- Use a paired patient/sample-group bootstrap (2,000 replicates, seed 42) of fixed prediction errors for RMSE and MAE improvement; conditional uncertainty does not capture full refitting or external validation.",
            "- Output predictions before reading held-out labels. Report coverage, unseen-lineage fallback and out-of-range predictions. Keep row-level predictions local. Do not retune after opening the holdout.",
            "- This internal holdout was partially characterized during aggregate feasibility QC before split creation. No external or unseen-lineage generalization is implied.","",
            "The JSON locks final alphas, source file checksums, prior report and code checksums. Step 14B requires an explicit evaluation command."]
    (LOCK_PATH.parent/"final_protocol_v1.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
