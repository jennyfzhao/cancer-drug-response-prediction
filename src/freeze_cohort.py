"""Freeze eligible models and outcome-blind, group-disjoint splits.

Row-level outputs stay in git-ignored data/processed. Only split counts,
rules and hashes are written to the shareable audit directory.
"""
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict

from audit_cohort import eligibility
from audit_inputs import FILES, ROOT, manifest, read_ids
from audit_screens import PREFERRED, load_screen_rows


def group_order(group, seed, purpose):
    return hashlib.sha256(f"{seed}:{purpose}:{group}".encode()).hexdigest()


def allocate_groups(model_groups, seed, fraction, n_folds):
    """Map each patient/sample group to holdout or a development CV fold.

    Holdout is selected by hash order, without consulting the outcomes.
    Remaining groups are assigned largest first to the smallest fold,
    with hash-based tie-breaking. All models in a group stay together.
    """
    if not 0 < fraction < 1 or n_folds < 2:
        raise ValueError("Invalid fraction or number of folds")
    if any(not g or not g.strip() for g in model_groups.values()):
        raise ValueError("Missing patient/sample identifier; investigate before splitting")
    sizes = Counter(model_groups.values())
    order = sorted(sizes, key=lambda g: (group_order(g, seed, "holdout"), g))
    n_holdout = max(1, round(fraction * len(order)))
    if len(order) - n_holdout < n_folds:
        raise ValueError("Too few groups for requested holdout and folds")
    assignments = {g: ("holdout", None) for g in order[:n_holdout]}
    loads = [0] * n_folds
    remaining = sorted(order[n_holdout:],
                       key=lambda g: (-sizes[g], group_order(g, seed, "cv"), g))
    for g in remaining:
        fold = min(range(n_folds), key=lambda f: (loads[f], f))
        assignments[g] = ("development", fold)
        loads[fold] += sizes[g]
    return assignments


def validate_assignments(model_groups, assignments, n_folds):
    if set(assignments) != set(model_groups.values()):
        raise ValueError("Group assignments do not cover the cohort exactly")
    if set(assignments.values()) != {("holdout", None)} | {
            ("development", f) for f in range(n_folds)}:
        raise ValueError("Missing or invalid split assignments")


def make_cohort(rows, metadata, expression):
    records = []
    for model in sorted(rows):
        if model not in metadata or eligibility(metadata[model], expression.get(model, 0)):
            continue
        m = metadata[model]
        r = rows[model]
        records.append({"ModelID": model, "PatientID": m["PatientID"].strip(),
                        "lineage": m["OncotreeLineage"], "auc": r["auc"], "curve_r2": r["r2"]})
    return records


def csv_bytes(records, fields):
    f = io.StringIO(newline="")
    writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return f.getvalue().encode("utf-8")


def write_csv(path, records, fields):
    path.write_bytes(csv_bytes(records, fields))


def main():
    config = json.loads((ROOT / "config/cohort_v1.json").read_text())
    if (config["drug"], config["screen"], config["endpoint"], config["minimum_curve_r2"],
        config["group_column"], config["split_algorithm"]) != (
            "trametinib", PREFERRED, "auc", None, "PatientID", "sha256_group_order_v1"):
        raise ValueError("Unsupported cohort protocol; create a new version explicitly")

    expected = json.loads((ROOT / "results/audit/input_manifest.json").read_text())
    observed = {k: manifest(ROOT / v) for k, v in FILES.items()}
    if expected != observed:
        raise ValueError("Input hashes differ from the feasibility audit; review before freezing")

    screens, _, _ = load_screen_rows(ROOT / FILES["response"])
    expression, info = read_ids(ROOT / FILES["expression"], use_default=True)
    if not info["default_profile_flag"]:
        raise ValueError("Missing expression default-profile flag")
    with (ROOT / FILES["metadata"]).open(newline="", encoding="utf-8-sig") as f:
        metadata = {}
        for row in csv.DictReader(f):
            if row["ModelID"] in metadata:
                raise ValueError("Duplicate metadata ModelID")
            metadata[row["ModelID"]] = row
    records = make_cohort(screens[PREFERRED], metadata, expression)
    if len(records) != config["expected_models"]:
        raise ValueError("Unexpected eligible model count; inspect cohort audit")
    if len({r["ModelID"] for r in records}) != len(records):
        raise ValueError("Duplicate models in cohort")

    model_groups = {r["ModelID"]: r["PatientID"] for r in records}
    assignments = allocate_groups(model_groups, config["split_seed"],
                                  config["holdout_group_fraction"], config["development_cv_folds"])
    validate_assignments(model_groups, assignments, config["development_cv_folds"])
    for r in records:
        r["split"], r["cv_fold"] = assignments[r["PatientID"]]
    dev = [r for r in records if r["split"] == "development"]
    test = [r for r in records if r["split"] == "holdout"]
    if {r["PatientID"] for r in dev} & {r["PatientID"] for r in test}:
        raise ValueError("Group leakage between development and holdout")

    out = ROOT / "data/processed/cohort_v1"
    out.mkdir(parents=True, exist_ok=True)
    ids = ["ModelID", "PatientID", "lineage", "split", "cv_fold"]
    assignment_hash = hashlib.sha256(csv_bytes(records, ids)).hexdigest()
    locked_report = ROOT / "results/audit/split_v1.json"
    if locked_report.exists():
        locked = json.loads(locked_report.read_text())
        if (locked["assignment_sha256"] != assignment_hash or locked["config"] != config
                or locked["input_manifest"] != observed):
            raise ValueError("Frozen v1 split would change; create and document a new protocol version")
    write_csv(out / "assignments.csv", records, ids)
    write_csv(out / "development.csv", dev, ids + ["auc", "curve_r2"])
    write_csv(out / "holdout.csv", test, ids + ["auc", "curve_r2"])

    counts = lambda rs: {"models": len(rs), "groups": len({r["PatientID"] for r in rs})}
    dev_lin = Counter(r["lineage"] for r in dev)
    test_lin = Counter(r["lineage"] for r in test)
    report = {"config": config, "input_manifest": observed,
              "assignment_sha256": assignment_hash,
              "cohort": counts(records), "development": counts(dev), "holdout": counts(test),
              "group_overlap": 0,
              "development_cv_folds": {str(f): counts([r for r in dev if r["cv_fold"] == f])
                                        for f in range(config["development_cv_folds"])},
              "lineage_counts": {k: {"development": dev_lin[k], "holdout": test_lin[k]}
                                  for k in sorted(dev_lin.keys() | test_lin.keys())},
              "lineages_absent_from_development": sorted(test_lin.keys() - dev_lin.keys()),
              "lineages_absent_from_holdout": sorted(dev_lin.keys() - test_lin.keys())}
    audit_dir = ROOT / "results/audit"
    (audit_dir / "split_v1.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = ["# Frozen cohort and grouped split (v1)", "",
             "No outcome values were used to allocate groups. Prior aggregate QC informed eligibility;",
             "holdout data are reserved for final evaluation, not model or feature selection.", "",
             "| Partition | Models | Patient/sample groups |", "|---|---:|---:|"]
    for part in ("cohort", "development", "holdout"):
        lines.append(f"| {part} | {report[part]['models']} | {report[part]['groups']} |")
    for fold, c in report["development_cv_folds"].items():
        lines.append(f"| Development CV fold {fold} | {c['models']} | {c['groups']} |")
    lines += ["", "Patient/sample ID overlap: **0**.", "",
              "## Lineage coverage", "", "| Lineage | Development | Holdout |", "|---|---:|---:|"]
    for k, c in report["lineage_counts"].items():
        lines.append(f"| {k} | {c['development']} | {c['holdout']} |")
    lines += ["", "Absent from development: " + (", ".join(report["lineages_absent_from_development"]) or "None"),
              "Absent from holdout: " + (", ".join(report["lineages_absent_from_holdout"]) or "None"), "",
              "The split is not lineage-stratified. Do not reroll it based on outcome or coverage. A lineage-only baseline must handle unseen lineages using a development-fitted fallback.", "",
              f"Assignment SHA-256: `{report['assignment_sha256']}`", "",
              "Local (Git-ignored) files: data/processed/cohort_v1/{assignments,development,holdout}.csv.",
              "Use development.csv only for EDA, feature selection, preprocessing and cross-validation.",
              "Use curve R² only for prespecified sensitivity subsets, not as a predictor.",
              "Technical reruns must not be treated as independent external validation."]
    (audit_dir / "split_v1.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
