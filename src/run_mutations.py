"""E03b: genotype QC and nested ridge comparisons for mutation/expression features."""
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict

import numpy as np
from threadpoolctl import threadpool_limits

from audit_inputs import ROOT, FILES, manifest
from explore_response import read_rows, validate_development
from run_expression import load_expression, select_impute, center_features, evaluate
from run_baselines import paired_bootstrap, metrics

RAW = ROOT/"data/raw/depmap_26q3"
FILES_MUT = {"hotspot":RAW/"OmicsSomaticMutationsMatrixHotspot.csv",
             "damaging":RAW/"OmicsSomaticMutationsMatrixDamaging.csv",
             "profiles":RAW/"OmicsProfiles.csv"}
META = ["","SequencingID","ModelID","ModelConditionID","IsDefaultEntryForModel","IsDefaultEntryForMC"]
MODELS = ("mutation","lineage_plus_mutation","expression_plus_mutation","lineage_plus_expression_plus_mutation")


def truth(value):
    return value.strip().casefold() in {"yes","true","1","1.0"}


def genotype(value):
    if value.strip().casefold() in {"","na","nan"}:
        return np.nan
    v=float(value)
    if v not in (0.,1.,2.):
        raise ValueError("Unexpected genotype encoding (expected 0, 1, 2, or missing)")
    return v


def read_profiles(path,wanted):
    mapping=defaultdict(list)
    with path.open(newline="",encoding="utf-8-sig") as f:
        reader=csv.DictReader(f)
        required={"ModelID","SequencingID","ModelConditionID","IsDefaultEntryForModel","DataType"}
        if not required<=set(reader.fieldnames or []):
            raise ValueError("Missing profile metadata fields")
        for r in reader:
            if r["ModelID"] in wanted and truth(r["IsDefaultEntryForModel"]) and r["DataType"].casefold() in {"wes","wgs"}:
                mapping[r["ModelID"]].append((r["SequencingID"],r["ModelConditionID"],r["DataType"].casefold()))
    if any(len(v)!=1 for v in mapping.values()):
        raise ValueError("Ambiguous default DNA profile")
    return {k:v[0] for k,v in mapping.items()}


def load_mutation_matrix(path,model_ids,panel,profiles):
    wanted=set(model_ids)
    found,sequencing={},{}
    codes=Counter()
    with path.open(newline="",encoding="utf-8-sig") as f:
        reader=csv.reader(f)
        header=next(reader)
        if header[:6]!=META or len(set(header[6:]))!=len(header[6:]):
            raise ValueError("Unexpected mutation matrix schema or duplicate gene headers")
        if any(not re.fullmatch(r".+ \((?:\d+|Unknown)\)",v) for v in header[6:]):
            raise ValueError("Unexpected mutation gene format")
        # Exact symbol AND Entrez identifier match to E03a panel.
        by_symbol=defaultdict(list)
        for j,h in enumerate(header[6:],6):
            by_symbol[h.rsplit(" (",1)[0]].append((h,j))
        cols=[]
        for gene in panel:
            symbol=gene.rsplit(" (",1)[0]
            mapped=by_symbol.get(symbol,[])
            if mapped and (len(mapped)!=1 or mapped[0][0]!=gene):
                raise ValueError("Ambiguous or inconsistent gene identifier in mutation matrix")
            if mapped:
                cols.append(mapped[0])
        if not cols:
            raise ValueError("No panel genes mapped")
        for row in reader:
            if len(row)!=len(header):
                raise ValueError("Malformed mutation matrix row")
            model=row[2]
            if model not in wanted or not truth(row[4]):
                continue
            if model in found:
                raise ValueError("Duplicate default genotype row")
            p=profiles.get(model)
            if p is None or (row[1],row[3])!=p[:2]:
                raise ValueError("Default matrix profile does not match DNA metadata")
            # Validate all calls in development rows, but retain only panel columns.
            counts=Counter(row[6:])
            for value,n in counts.items():
                parsed=genotype(value)
                codes["missing" if np.isnan(parsed) else str(int(parsed))]+=n
            vals=np.array([genotype(row[j]) for _,j in cols],dtype=float)
            found[model]=np.where(np.isnan(vals),np.nan,(vals>0).astype(float))
            sequencing[model]=row[1]
    coverage={"matrix_gene_count":len(header)-6,"unknown_entrez_gene_columns":sum(h.endswith(" (Unknown)") for h in header[6:]),"mapped_panel_genes":[h for h,_ in cols],
              "absent_panel_genes":[h for h in panel if h not in {g for g,_ in cols}],
              "default_models":len(found),"missing_profile_models":len(wanted-found.keys()),
              "genotype_counts_development":dict(codes)}
    return found,sequencing,coverage


def mutation_features(hot,dam,hot_ids,dam_ids,model_ids):
    ids=[]
    rows=[]
    for model in model_ids:
        if model not in hot or model not in dam:
            continue
        if hot_ids[model]!=dam_ids[model]:
            raise ValueError("Hotspot and damaging sequencing profiles differ")
        joined=np.concatenate([hot[model],dam[model]])
        if not np.isfinite(joined).all():
            continue
        ids.append(model)
        rows.append(joined)
    if not rows:
        raise ValueError("No complete matched mutation profiles")
    return ids,np.stack(rows)


def filter_mutations(train,val,cfg):
    if not np.isfinite(train).all() or not np.isfinite(val).all():
        raise ValueError("Missing calls must not be treated as zero")
    if not np.isin(train,[0,1]).all() or not np.isin(val,[0,1]).all():
        raise ValueError("Nonbinary mutation input")
    positives=train.sum(axis=0)
    keep=np.flatnonzero((positives>=cfg["min_training_positive"]) &
                        (len(train)-positives>=cfg["min_training_negative"]))
    if len(keep)==0:
        raise ValueError("No mutation features pass training prevalence filter")
    return train[:,keep],val[:,keep],keep


def make_prepare(n_expression):
    def prepare(x,rows,train,val,cfg):
        if {rows[i]["PatientID"] for i in train}&{rows[i]["PatientID"] for i in val}:
            raise ValueError("Patient/sample group leakage")
        e_train,e_val,e_genes=select_impute(x[train,:n_expression],x[val,:n_expression],
                                             cfg["max_genes"],cfg["minimum_training_observed_fraction"])
        m_train,m_val,m_genes=filter_mutations(x[train,n_expression:],x[val,n_expression:],cfg)
        y=np.array([rows[i]["auc"] for i in train])
        ltrain=np.array([rows[i]["lineage"] for i in train])
        lval=np.array([rows[i]["lineage"] for i in val])
        combined_train=np.column_stack([e_train,m_train])
        combined_val=np.column_stack([e_val,m_val])
        prepared={}
        for name in MODELS:
            a,b=(combined_train,combined_val) if "expression" in name else (m_train,m_val)
            prepared[name]=center_features(a,b,y,ltrain,lval,name.startswith("lineage"))
        return prepared,np.concatenate([e_genes,n_expression+m_genes])
    return prepare


def main():
    cfg=json.loads((ROOT/"config/e03b_mutations.json").read_text())
    lock=json.loads((ROOT/"results/audit/split_v1.json").read_text())
    base=json.loads((ROOT/"results/baselines/e01_baselines.json").read_text())
    exp=json.loads((ROOT/"results/expression/e02a_expression.json").read_text())
    module=json.loads((ROOT/"results/pathways/e03a_modules.json").read_text())
    processed=ROOT/"data/processed/cohort_v1"
    a,d=processed/"assignments.csv",processed/"development.csv"
    ah,dh=hashlib.sha256(a.read_bytes()).hexdigest(),hashlib.sha256(d.read_bytes()).hexdigest()
    if ah!=lock["assignment_sha256"] or ah!=exp["assignment_sha256"] or dh!=exp["development_sha256"] or ah!=module["assignment_sha256"] or dh!=module["development_sha256"]:
        raise ValueError("Frozen development data mismatch")
    if cfg["outer_folds"]!=lock["config"]["development_cv_folds"] or cfg["clip_predictions"]:
        raise ValueError("Unsupported mutation protocol")
    rows=validate_development(read_rows(d),read_rows(a))
    ids=[r["ModelID"] for r in rows]
    panel=[g for group in module["mapped_gene_headers"].values() for g in group]
    source_manifest={k:manifest(p) for k,p in FILES_MUT.items()}
    previous_report=ROOT/"results/mutations/e03b_mutations.json"
    if previous_report.exists():
        previous=json.loads(previous_report.read_text())
        if previous["mutation_input_manifest"]!=source_manifest or previous["config"]!=cfg:
            raise ValueError("E03b input or configuration changed; version the protocol before rerunning")
    profiles=read_profiles(FILES_MUT["profiles"],set(ids))
    hot,hs,hcov=load_mutation_matrix(FILES_MUT["hotspot"],ids,panel,profiles)
    dam,ds,dcov=load_mutation_matrix(FILES_MUT["damaging"],ids,panel,profiles)
    matched,mut=mutation_features(hot,dam,hs,ds,ids)
    # This version compares exactly matched full development cohorts. A missing
    # profile/call requires documenting a reduced matched-cohort protocol first.
    if matched!=ids:
        raise ValueError("Incomplete matched mutation coverage; audit/redefine matched cohort before modeling")
    names=["hotspot:"+g for g in hcov["mapped_panel_genes"]]+["damaging:"+g for g in dcov["mapped_panel_genes"]]
    expression_path=ROOT/FILES["expression"]
    if manifest(expression_path)!=lock["input_manifest"]["expression"]:
        raise ValueError("Expression input differs from frozen release")
    x,genes=load_expression(expression_path,ids)
    n_expression=x.shape[1]
    x=np.column_stack([x,mut])
    prepare=make_prepare(n_expression)
    out_local=processed/"e03b"
    out_local.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out_local/"development_mutations.npz",mutation=mut,
                        features=np.array(names),model_ids=np.array(ids))
    results={}
    with threadpool_limits(limits=1):
        for name,cutoff in [("primary",None)]+[(f"curve_r2_ge_{v:g}",v)
                                               for v in lock["config"]["sensitivity_minimum_curve_r2"]]:
            print(f"Running mutation nested CV: {name}",flush=True)
            result,pred=evaluate(x,rows,cfg,cutoff,prepare,MODELS)
            for m in ("mean","lineage"):
                for k in ("rmse","mae","r2","spearman"):
                    if not math.isclose(result["pooled_metrics"][m][k],
                                        base["experiments"][name]["pooled_metrics"][m][k],abs_tol=1e-12):
                        raise ValueError("E01 baseline mismatch")
            # Match exact E02a OOF predictions for paired improvement estimates.
            epath=processed/"e02a"/f"{name}_oof.csv"
            previous={r["ModelID"]:r for r in read_rows(epath)}
            if set(previous)!={r["ModelID"] for r in pred}:
                raise ValueError("E02a OOF rows do not match E03b")
            for r in pred:
                old=previous[r["ModelID"]]
                if r["PatientID"]!=old["PatientID"] or str(r["cv_fold"])!=old["cv_fold"] or r["auc"]!=float(old["auc"]):
                    raise ValueError("E02a OOF metadata or label mismatch")
            y=[r["auc"] for r in pred]
            for m in ("expression","lineage_plus_expression"):
                recalculated=metrics(y,[float(previous[r["ModelID"]][m]) for r in pred])
                if not math.isclose(recalculated["rmse"],exp["experiments"][name]["pooled_metrics"][m]["rmse"],abs_tol=1e-12):
                    raise ValueError("E02a OOF metric mismatch")
            for new,old in [("expression_plus_mutation","expression"),
                            ("lineage_plus_expression_plus_mutation","lineage_plus_expression")]:
                pairs=[{"PatientID":r["PatientID"],"auc":r["auc"],
                        "mean":float(previous[r["ModelID"]][old]),"lineage_prediction":r[new]} for r in pred]
                result.setdefault("increment_over_matched_expression",{})[new]={
                    "rmse_improvement":exp["experiments"][name]["pooled_metrics"][old]["rmse"]-result["pooled_metrics"][new]["rmse"],
                    "conditional_paired_bootstrap":paired_bootstrap(pairs)}
            for f in result["folds"]:
                f["combined_selected_feature_count"]=f.pop("selected_gene_count")
                train=[i for i,r in enumerate(rows) if int(r["cv_fold"])!=f["fold"] and
                       (cutoff is None or (r["curve_r2"] is not None and r["curve_r2"]>=cutoff))]
                _,_,keep=filter_mutations(mut[train],mut[train],cfg)
                f["mutation_feature_count"]=len(keep)
            result.pop("gene_selection_outer_fold_frequency")
            results[name]=result
            with (out_local/f"{name}_oof.csv").open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(pred[0]),lineterminator="\n")
                w.writeheader()
                w.writerows(sorted(pred,key=lambda r:r["ModelID"]))
    report={"experiment":"E03b","partition":"development_only","config":cfg,
            "assignment_sha256":ah,"development_sha256":dh,"mutation_input_manifest":source_manifest,
            "profile_types":dict(Counter(profiles[m][2] for m in matched)),
            "coverage":{"hotspot":hcov,"damaging":dcov,"matched_models":len(matched)},
            "panel_feature_presence_counts":dict(zip(names,mut.sum(axis=0).astype(int).tolist())),
            "experiments":results}
    out=ROOT/"results/mutations"
    out.mkdir(parents=True,exist_ok=True)
    (out/"e03b_mutations.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    fmt=lambda v:"undefined" if v is None else f"{v:.4f}"
    lines=["# E03b — Matched mutation and transcriptomic regression","",
           f"Development only: {len(matched)} models, unique matching default DNA sequencing profile in both matrices, {len(names)} mapped category-specific binary features. No holdout profiles or labels used.","",
           "| Matrix | Source genes | Mapped panel genes | Absent panel genes | Covered development models |",
           "|---|---:|---:|---:|---:|",
           f"| Hotspot | {hcov['matrix_gene_count']} | {len(hcov['mapped_panel_genes'])} | {len(hcov['absent_panel_genes'])} | {hcov['default_models']} |",
           f"| Damaging | {dcov['matrix_gene_count']} | {len(dcov['mapped_panel_genes'])} | {len(dcov['absent_panel_genes'])} | {dcov['default_models']} |","",
           "Collapse 1/2 to presence (not zygosity), 0 indicates no called mutation of the specified category in the supplied matrix. Missing columns are omitted, not imputed as mutation-negative. All mapped panel calls complete. Source file hashes and full genotype counts in JSON.","",
           "Restrict mutations to the fixed E03a panel; separate hotspot and LikelyLoF categories. Within each training fold require ≥3 positives and ≥3 negatives per feature; choose up to 1,000 expression genes by training variance using the E02a rules. Standardize each feature in the corresponding training data. Reuse the same five outer/four inner group-disjoint folds and alpha grid. Lineage-adjusted models use training-lineage centering. No clipping.","",
           "## Pooled out-of-fold metrics","","| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |","|---|---:|---|---:|---:|---:|---:|"]
    for name,r in results.items():
        all_models={**r["pooled_metrics"],"expression_E02a":exp["experiments"][name]["pooled_metrics"]["expression"],
                    "lineage_plus_expression_E02a":exp["experiments"][name]["pooled_metrics"]["lineage_plus_expression"]}
        for m,v in all_models.items():
            lines.append(f"| {name} | {v['n']} | {m} | "+" | ".join(fmt(v[k]) for k in ("rmse","mae","r2","spearman"))+" |")
    lines+=["","## Increment over matched E02a expression models",""]
    for name,inc in results["primary"]["increment_over_matched_expression"].items():
        lo,hi=inc["conditional_paired_bootstrap"]["rmse_improvement_95pct_percentile_interval"]
        lines.append(f"- {name}: RMSE improvement {fmt(inc['rmse_improvement'])}, conditional paired group-bootstrap interval [{lo:.4f}, {hi:.4f}].")
    lines+=["","## Interpretation","",
            "Mutation-only improves on the global mean but not the lineage-only baseline in the primary cohort. The expression-plus-mutation model has only a very small RMSE improvement over expression alone, and the paired interval includes zero; its Spearman correlation is slightly lower. Adding the targeted mutations does not establish a meaningful predictive gain over transcriptomics in this experiment. The stricter curve-quality subset slightly favors expression alone.",
            "","## Limitations","",
            "This is a targeted panel analysis rather than comprehensive mutation profiling. Binary calls lose allele-fraction information, do not capture copy-number changes, and do not establish functional activation or loss. DNA profile metadata verifies identifiers, not per-locus callability. Mutation prevalence is sparse; equal regularization per standardized feature may favor the much larger expression block. Nested development CV and fixed-OOF bootstrap intervals are internal evidence only; no holdout/external conclusions."]
    (out/"e03b_mutations.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
