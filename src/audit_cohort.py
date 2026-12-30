"""Audit model eligibility and fitted response quality before cohort freeze."""
import csv
import json
import statistics
from collections import Counter

from audit_inputs import FILES, ROOT, read_ids
from audit_screens import PREFERRED, load_screen_rows

THRESHOLDS = (0, 0.25, 0.5, 0.75)


def eligibility(row, expression_count):
    """Return an explicit exclusion reason, or None for the candidate cohort."""
    if expression_count != 1:
        return "missing_or_nonunique_default_expression"
    if row["ModelType"] != "Cell Line":
        return "not_cell_line"
    if row["OncotreePrimaryDisease"].strip().casefold() == "non-cancerous":
        return "non_cancerous"
    if not all(row[k].strip() for k in ("DepmapModelType", "OncotreeLineage", "OncotreePrimaryDisease")):
        return "ambiguous_cancer_annotation"
    if row["EngineeredModel"].strip():
        return "engineered_model"
    return None


def describe(values):
    values = sorted(v for v in values if v is not None)
    if not values:
        return {"n": 0}
    quartiles = statistics.quantiles(values, method="inclusive") if len(values) > 1 else values * 3
    return dict(n=len(values), minimum=values[0], q1=quartiles[0],
                median=statistics.median(values), q3=quartiles[2], maximum=values[-1])


def audit(rows, meta, expression):
    excluded = Counter()
    candidate = []
    for model, response in rows.items():
        if model not in meta:
            excluded["missing_metadata"] += 1
            continue
        reason = eligibility(meta[model], expression.get(model, 0))
        if reason:
            excluded[reason] += 1
        else:
            candidate.append((response, meta[model]))
    lineages = Counter(m["OncotreeLineage"] for _, m in candidate)
    patients = Counter(m["PatientID"] for _, m in candidate if m["PatientID"])
    sensitivity = []
    for threshold in THRESHOLDS:
        kept = [(r,m) for r,m in candidate if r["r2"] is not None and r["r2"] >= threshold]
        counts = Counter(m["OncotreeLineage"] for _,m in kept)
        sensitivity.append({"minimum_curve_r2": threshold, "models_retained": len(kept),
                            "fraction_retained": len(kept)/len(candidate) if candidate else None,
                            "lineages_retained": len(counts),
                            "lineage_counts": dict(sorted(counts.items())),
                            "auc": describe([r["auc"] for r,_ in kept])})
    return {"screen": PREFERRED, "screen_eligible_models_before_metadata_qc": len(rows),
            "exclusions_first_reason": dict(sorted(excluded.items())),
            "candidate_models": len(candidate),
            "lineage_counts": dict(sorted(lineages.items())),
            "candidate_annotations_without_oncotree_code": dict(sorted(Counter(
                m["OncotreePrimaryDisease"] for _, m in candidate if not m["OncotreeCode"].strip()).items())),
            "models_missing_patient_id": sum(not m["PatientID"] for _, m in candidate),
            "patient_ids_with_multiple_models": sum(n > 1 for n in patients.values()),
            "curve_r2": describe([r["r2"] for r,_ in candidate]),
            "missing_curve_r2": sum(r["r2"] is None for r,_ in candidate),
            "auc": describe([r["auc"] for r,_ in candidate]),
            "fit_threshold_sensitivity": sensitivity}


def main():
    screens, _, _ = load_screen_rows(ROOT / FILES["response"])
    expression, _ = read_ids(ROOT / FILES["expression"], use_default=True)
    with (ROOT / FILES["metadata"]).open(newline="", encoding="utf-8-sig") as f:
        meta = {}
        for row in csv.DictReader(f):
            key = row["ModelID"]
            if key in meta:
                raise ValueError("Duplicate model metadata ID; investigate")
            meta[key] = row
    report = audit(screens[PREFERRED], meta, expression)
    out = ROOT / "results/audit"
    out.mkdir(parents=True, exist_ok=True)
    (out / "cohort_qc.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = ["# Cohort eligibility and curve-quality audit", "",
             "Candidate cohort only; no model has been trained and no fit cutoff has been selected.", "",
             f"- Screen: {PREFERRED}", f"- Screen-eligible models: {report['screen_eligible_models_before_metadata_qc']}",
             f"- Candidate models after metadata/expression checks: {report['candidate_models']}",
             f"- Missing curve R²: {report['missing_curve_r2']}",
             f"- Patient IDs with multiple models: {report['patient_ids_with_multiple_models']}",
             f"- Models without patient IDs: {report['models_missing_patient_id']}", "", "## Exclusions (first applicable reason)", ""]
    lines.extend(f"- {k.replace('_', ' ')}: {v}" for k,v in report["exclusions_first_reason"].items())
    lines += ["", "## Candidate models without OncoTree code", ""]
    lines.extend(f"- {k}: {v}" for k,v in report["candidate_annotations_without_oncotree_code"].items())
    lines += ["", "DepMap permits custom model-type codes. These models have explicit disease, lineage and DepMap type annotations and remain provisional candidates.", "", "## Fitted response distributions", "", "| Metric | N | Minimum | Q1 | Median | Q3 | Maximum |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for key in ("auc", "curve_r2"):
        d = report[key]
        vals = [str(d["n"])] + [f"{d[k]:.3f}" if k in d else "NA" for k in ("minimum","q1","median","q3","maximum")]
        lines.append(f"| {key} | " + " | ".join(vals) + " |")
    lines += ["", "## Illustrative fit-quality thresholds", "", "| Minimum curve R² | Retained | Percent | Lineages | Median AUC |",
              "|---:|---:|---:|---:|---:|"]
    for item in report["fit_threshold_sensitivity"]:
        fraction, median = item["fraction_retained"], item["auc"].get("median")
        pct = f"{100*fraction:.1f}%" if fraction is not None else "NA"
        med = f"{median:.3f}" if median is not None else "NA"
        lines.append(f"| {item['minimum_curve_r2']:.2f} | {item['models_retained']} | {pct} | {item['lineages_retained']} | {med} |")
    lines += ["", "Curve R² describes dose-response fit, not predictive model performance. A low R² may reflect noisy or flat response curves; the supplied table has no convergence column despite the README documenting one. No hard cutoff is justified by this audit alone. Thresholds are exploratory, not tuned for predictive accuracy.", "",
              "Candidate eligibility assumes a unique default expression profile, a clearly annotated cancer cell line, and no annotated engineering. Empty engineering fields are treated as not annotated, not proof the model is unmodified. See JSON for lineage retention by threshold. Only aggregate outputs are generated."]
    (out / "cohort_qc.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
