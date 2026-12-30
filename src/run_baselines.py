"""E01: fixed, group-disjoint development CV for mean and lineage predictors."""
import csv
import hashlib
import json
import math
import random
import statistics as stats
from collections import defaultdict

from audit_inputs import ROOT
from audit_screens import pearson, ranks
from explore_response import read_rows, validate_development

BOOTSTRAP_REPS = 2000
BOOTSTRAP_SEED = 42


def fit_predict(train, validation):
    """Calculate both benchmarks using training labels only."""
    if not train:
        raise ValueError("Empty training fold")
    if {r["PatientID"] for r in train} & {r["PatientID"] for r in validation}:
        raise ValueError("Patient/sample group overlap between training and validation")
    overall = stats.mean(r["auc"] for r in train)
    by_lineage = defaultdict(list)
    for r in train:
        by_lineage[r["lineage"]].append(r["auc"])
    means = {k: stats.mean(v) for k, v in by_lineage.items()}
    return [{"ModelID": r["ModelID"], "PatientID": r["PatientID"],
             "lineage": r["lineage"], "cv_fold": r["cv_fold"], "auc": r["auc"],
             "mean": overall, "lineage_prediction": means.get(r["lineage"], overall),
             "lineage_fallback": r["lineage"] not in means}
            for r in validation]


def metrics(y, pred):
    if len(y) != len(pred) or not y:
        raise ValueError("Invalid metric arrays")
    errors = [a-b for a,b in zip(y,pred)]
    sse = sum(e*e for e in errors)
    center = stats.mean(y)
    sst = sum((a-center)**2 for a in y)
    return {"n": len(y), "rmse": math.sqrt(sse/len(y)),
            "mae": stats.mean(abs(e) for e in errors),
            "r2": 1-sse/sst if sst > 0 else None,
            "spearman": pearson(ranks(y), ranks(pred))}


def summarize_predictions(rows):
    y = [r["auc"] for r in rows]
    return {"mean": metrics(y, [r["mean"] for r in rows]),
            "lineage": metrics(y, [r["lineage_prediction"] for r in rows])}


def paired_bootstrap(rows, reps=BOOTSTRAP_REPS, seed=BOOTSTRAP_SEED):
    """Paired group bootstrap of fixed OOF errors (conditional, no refits)."""
    groups = defaultdict(list)
    for r in rows:
        groups[r["PatientID"]].append(r)
    blocks = []
    for group in sorted(groups):
        rs = groups[group]
        blocks.append((len(rs),
                       sum((r["auc"]-r["mean"])**2 for r in rs),
                       sum((r["auc"]-r["lineage_prediction"])**2 for r in rs),
                       sum(abs(r["auc"]-r["mean"]) for r in rs),
                       sum(abs(r["auc"]-r["lineage_prediction"]) for r in rs)))
    if len(blocks)<2 or reps<2:
        return None
    rng = random.Random(seed)
    rmse, mae = [], []
    for _ in range(reps):
        n, mse0, mse1, abs0, abs1 = map(sum, zip(*(blocks[rng.randrange(len(blocks))]
                                                      for _ in blocks)))
        rmse.append(math.sqrt(mse0/n)-math.sqrt(mse1/n))
        mae.append((abs0-abs1)/n)
    def interval(values):
        q = stats.quantiles(values, n=40, method="inclusive")
        return [q[0], q[-1]]
    return {"replicates": reps, "seed": seed,
            "rmse_improvement_95pct_percentile_interval": interval(rmse),
            "mae_improvement_95pct_percentile_interval": interval(mae),
            "interpretation": "Conditional on fixed cross-validated predictions; not a full model-refitting or external-validation interval."}


def evaluate(rows, n_folds, minimum_curve_r2=None):
    subset = [r for r in rows if minimum_curve_r2 is None or
              (r["curve_r2"] is not None and r["curve_r2"] >= minimum_curve_r2)]
    if len({r["ModelID"] for r in subset}) != len(subset):
        raise ValueError("Duplicate model IDs")
    if {int(r["cv_fold"]) for r in subset} != set(range(n_folds)):
        raise ValueError("Missing or invalid CV fold")
    all_predictions, folds = [], []
    group_folds = defaultdict(set)
    for r in subset:
        group_folds[r["PatientID"]].add(int(r["cv_fold"]))
    if any(len(folds)>1 for folds in group_folds.values()):
        raise ValueError("Patient/sample group occurs in multiple CV folds")
    for fold in range(n_folds):
        train = [r for r in subset if int(r["cv_fold"]) != fold]
        val = [r for r in subset if int(r["cv_fold"]) == fold]
        predictions = fit_predict(train, val)
        all_predictions.extend(predictions)
        folds.append({"fold": fold, "train_models": len(train), "validation_models": len(val),
                      "fallback_predictions": sum(r["lineage_fallback"] for r in predictions),
                      "metrics": summarize_predictions(predictions)})
    if {r["ModelID"] for r in all_predictions} != {r["ModelID"] for r in subset} or len(all_predictions)!=len(subset):
        raise ValueError("Incomplete or repeated out-of-fold predictions")
    pooled = summarize_predictions(all_predictions)
    difference = {k: pooled["mean"][k]-pooled["lineage"][k] for k in ("rmse","mae")}
    return {"minimum_curve_r2": minimum_curve_r2, "models": len(subset),
            "groups": len(group_folds), "folds": folds,
            "lineage_fallback_predictions": sum(r["lineage_fallback"] for r in all_predictions),
            "pooled_metrics": pooled, "improvement_mean_minus_lineage": difference,
            "conditional_paired_bootstrap": paired_bootstrap(all_predictions)}, all_predictions


def main():
    processed = ROOT / "data/processed/cohort_v1"
    lock = json.loads((ROOT / "results/audit/split_v1.json").read_text())
    assignments_path = processed / "assignments.csv"
    if hashlib.sha256(assignments_path.read_bytes()).hexdigest() != lock["assignment_sha256"]:
        raise ValueError("Frozen assignments checksum mismatch")
    development_path = processed / "development.csv"
    rows = validate_development(read_rows(development_path), read_rows(assignments_path))
    if len(rows) != lock["development"]["models"]:
        raise ValueError("Unexpected development count")
    config = lock["config"]
    if config["minimum_curve_r2"] is not None:
        raise ValueError("Unexpected primary threshold; review protocol")
    results = {}
    out_local = processed / "e01"
    out_local.mkdir(parents=True, exist_ok=True)
    for name, cutoff in [("primary", None)] + [
            (f"curve_r2_ge_{v:g}", v) for v in config["sensitivity_minimum_curve_r2"]]:
        result, predictions = evaluate(rows, config["development_cv_folds"], cutoff)
        results[name] = result
        # Row-level OOF predictions retained locally for paired comparisons.
        with (out_local / f"{name}_oof.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(predictions[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(predictions, key=lambda r:r["ModelID"]))
    report = {"experiment": "E01", "partition": "development_only",
              "assignment_sha256": lock["assignment_sha256"],
              "development_sha256": hashlib.sha256(development_path.read_bytes()).hexdigest(),
              "experiments": results}
    out = ROOT / "results/baselines"
    out.mkdir(parents=True, exist_ok=True)
    (out / "e01_baselines.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    fmt = lambda x: "undefined" if x is None else f"{x:.4f}"
    lines = ["# E01 — Mean versus lineage-only prediction", "",
             "Development-only 5-fold group-disjoint CV; no holdout labels were read. Each validation prediction uses only training-fold outcomes. The lineage model predicts the mean training AUC for that lineage; unseen lineages use the global training mean. No hyperparameters or molecular predictors were used.", "",
             "## Pooled out-of-fold performance", "",
             "| Cohort | N | Model | RMSE ↓ | MAE ↓ | Predictive R² ↑ | Spearman ↑ |",
             "|---|---:|---|---:|---:|---:|---:|"]
    for name, result in results.items():
        for model, m in result["pooled_metrics"].items():
            lines.append(f"| {name} | {m['n']} | {model} | " +
                         " | ".join(fmt(m[k]) for k in ("rmse","mae","r2","spearman")) + " |")
    primary = results["primary"]
    lines += ["", "## Primary comparison and conditional uncertainty", "",
              f"- RMSE improvement (mean minus lineage): {fmt(primary['improvement_mean_minus_lineage']['rmse'])}",
              f"- MAE improvement (mean minus lineage): {fmt(primary['improvement_mean_minus_lineage']['mae'])}",
              f"- Unseen-lineage fallback predictions: {primary['lineage_fallback_predictions']}/{primary['models']}"]
    boot = primary["conditional_paired_bootstrap"]
    if boot:
        for key, label in [("rmse_improvement_95pct_percentile_interval", "RMSE"),
                           ("mae_improvement_95pct_percentile_interval", "MAE")]:
            lo, hi = boot[key]
            lines.append(f"- {label} improvement: 95% paired patient/sample-group bootstrap percentile interval [{lo:.4f}, {hi:.4f}] (2,000 replicates).")
    lines += ["", "Bootstrap intervals condition on fixed OOF predictions and do not capture training/refitting uncertainty or establish external generalization.", "",
              "## Primary fold results", "",
              "| Fold | Training N | Validation N | Mean RMSE | Lineage RMSE | Lineage fallback N |",
              "|---:|---:|---:|---:|---:|---:|"]
    for f in primary["folds"]:
        lines.append(f"| {f['fold']} | {f['train_models']} | {f['validation_models']} | "
                     f"{f['metrics']['mean']['rmse']:.4f} | {f['metrics']['lineage']['rmse']:.4f} | {f['fallback_predictions']} |")
    lines += ["", "## Interpretation and limitations", "",
              f"- Primary lineage RMSE is {100*primary['improvement_mean_minus_lineage']['rmse']/primary['pooled_metrics']['mean']['rmse']:.1f}% lower than the global mean benchmark. This measures the contribution of lineage context under the fixed development folds, not causality or a clinical effect.",
              "",
              "- Predictive R² uses pooled OOF labels as its denominator reference and is distinct from the dose-response curve-fit R². Spearman is undefined for constant predictions; pooled fold-specific mean predictions can vary solely because training means differ.",
              "- Sensitivity cohorts refit both predictors on the prespecified curve-fit subsets, using the same fold assignments. Their outcome distributions and sample sizes differ, so do not compare metrics across cohorts as evidence that filtering improves prediction.",
              "- These are internal development CV benchmarks, not final holdout performance. The split is not lineage-stratified; related models are grouped by shared tissue-sample IDs, not verified unique donors.",
              "- Row-level OOF predictions are Git-ignored; use them locally for paired comparisons with molecular models. Next: gene expression within the same frozen folds."]
    (out / "e01_baselines.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:lines.index("## Interpretation and limitations")]))


if __name__ == "__main__":
    main()
