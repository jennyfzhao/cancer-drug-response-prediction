"""Compare trametinib screening runs before defining a modeling cohort."""
import csv
import json
import math
import statistics as stats
from collections import Counter
from pathlib import Path

from audit_inputs import ROOT, FILES, read_ids

PREFERRED = "MTS010"
ORIGINAL = "HTS002"


def ranks(values):
    result = [0.0] * len(values)
    order = sorted(range(len(values)), key=values.__getitem__)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        for k in range(i, j):
            result[order[k]] = (i + j + 1) / 2
        i = j
    return result


def pearson(x, y):
    if len(x) < 2:
        return None
    mx, my = stats.mean(x), stats.mean(y)
    dx, dy = [v-mx for v in x], [v-my for v in y]
    denom = math.sqrt(sum(v*v for v in dx) * sum(v*v for v in dy))
    return sum(a*b for a, b in zip(dx, dy)) / denom if denom else None


def numeric(value):
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def summarize(values):
    return {"n": len(values), "min": min(values), "median": stats.median(values),
            "max": max(values)} if values else {"n": 0}


def load_screen_rows(path):
    screens = {}
    total, exclusions = Counter(), Counter()
    with path.open(newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if row["name"].strip().casefold() != "trametinib":
                continue
            screen = row["screen_id"]
            total[screen] += 1
            auc = numeric(row["auc"])
            model = row["depmap_id"]
            if not model.startswith("ACH-") or row["passed_str_profiling"].upper() != "TRUE" or auc is None:
                exclusions[screen] += 1
                continue
            group = screens.setdefault(screen, {})
            if model in group:
                raise ValueError(f"Multiple records per model in {screen}; investigate before selection")
            group[model] = {"auc": auc, "r2": numeric(row["r2"])}
    return screens, total, exclusions


def main():
    screens, total, exclusions = load_screen_rows(ROOT / FILES["response"])
    expr, _ = read_ids(ROOT / FILES["expression"], use_default=True)
    with (ROOT / FILES["metadata"]).open(newline="", encoding="utf-8-sig") as f:
        meta = {r["ModelID"]: r for r in csv.DictReader(f)}
    report = {"note": "Aggregate screen audit; not a trained model or final QC cohort.", "screens": {}}
    for name, rows in screens.items():
        eligible = rows.keys() & expr.keys() & meta.keys()
        lineage = Counter(meta[i]["OncotreeLineage"] or "Unknown" for i in eligible)
        patient = Counter(meta[i]["PatientID"] for i in eligible if meta[i]["PatientID"])
        report["screens"][name] = {
            "drug_rows": total[name], "excluded_missing_ACH_failed_STR_or_nonfinite": exclusions[name],
            "unique_STR_pass_finite_models": len(rows), "with_expression_and_metadata": len(eligible),
            "auc": summarize([r["auc"] for r in rows.values()]),
            "r2": summarize([r["r2"] for r in rows.values() if r["r2"] is not None]),
            "lineages": dict(lineage.most_common()),
            "patients_with_multiple_models": sum(n > 1 for n in patient.values()),
            "models_missing_patient_ID": sum(not meta[i]["PatientID"] for i in eligible),
        }
    both = sorted(screens[PREFERRED].keys() & screens[ORIGINAL].keys())
    x = [screens[ORIGINAL][i]["auc"] for i in both]
    y = [screens[PREFERRED][i]["auc"] for i in both]
    report["paired_screen_comparison"] = {
        "paired_models": len(both), "median_absolute_auc_difference": stats.median(abs(a-b) for a,b in zip(x,y)),
        "spearman": pearson(ranks(x), ranks(y)),
        "median_signed_difference_MTS010_minus_HTS002": stats.median(b-a for a,b in zip(x,y)),
    }
    output = ROOT / "results/audit"
    output.mkdir(parents=True, exist_ok=True)
    (output / "screen_comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = ["# Trametinib screen comparison", "", "Aggregate audit; not a final modeling cohort.", "",
             "| Metric | HTS002 | MTS010 |", "|---|---:|---:|"]
    for metric in ["drug_rows", "excluded_missing_ACH_failed_STR_or_nonfinite",
                   "unique_STR_pass_finite_models", "with_expression_and_metadata", "patients_with_multiple_models"]:
        lines.append(f"| {metric.replace('_',' ')} | {report['screens'][ORIGINAL][metric]} | {report['screens'][PREFERRED][metric]} |")
    for metric in ["auc", "r2"]:
        lines.append(f"| Median {metric.upper()} | {report['screens'][ORIGINAL][metric]['median']:.3f} | {report['screens'][PREFERRED][metric]['median']:.3f} |")
    pair = report["paired_screen_comparison"]
    lines += ["", f"Paired models: {pair['paired_models']}; Spearman correlation: {pair['spearman']:.3f}; "
              f"median absolute AUC difference: {pair['median_absolute_auc_difference']:.3f}.",
              "", "## Preferred screen lineage coverage", "", "| Lineage | Models |", "|---|---:|"]
    lines += [f"| {k} | {v} |" for k,v in report["screens"][PREFERRED]["lineages"].items()]
    lines += ["", "The source README recommends MTS010 when available. A single-screen primary cohort avoids combining batches. "
              "Consider HTS002 as a paired technical sensitivity analysis rather than independent validation. "
              "Investigate fit quality and lineage representation before a final cohort is frozen."]
    (output / "screen_comparison.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
