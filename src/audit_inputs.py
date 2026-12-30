"""Phase 0 audit: inspect inputs and measure potential cohort overlap."""
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "metadata": "data/raw/depmap_26q3/Model.csv",
    "expression": "data/raw/depmap_26q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
    "response": "data/raw/prism_19q4/secondary-screen-dose-response-curve-parameters.csv",
}


def manifest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size,
            "sha256": h.hexdigest()}


def find_field(fields, *candidates, required=True):
    mapped = {k.strip().casefold(): k for k in fields if k is not None}
    for name in candidates:
        if name.casefold() in mapped:
            return mapped[name.casefold()]
    if required:
        raise ValueError(f"Expected one of {candidates}; header starts {list(fields)[:16]}")
    return None


def read_ids(path, use_default=False):
    counts = Counter()
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        fields = next(reader)
        key = find_field(fields, "ModelID", "DepMap_ID", "depmap_id")
        flag = find_field(fields, "IsDefaultEntryForModel", "IsDefaultEntryModel",
                          required=False) if use_default else None
        idx = fields.index(key)
        flag_idx = fields.index(flag) if flag else None
        for row in reader:
            if not row:
                continue
            if flag_idx is not None and row[flag_idx].strip().casefold() not in {"true", "1", "yes", "1.0"}:
                continue
            model = row[idx].strip()
            if model.startswith("ACH-"):
                counts[model] += 1
    return counts, {"id_column": key, "default_profile_flag": flag,
                    "header_column_count": len(fields),
                    "models_with_multiple_rows": sum(n > 1 for n in counts.values())}


def response_ids(path, drug="trametinib"):
    counts = Counter()
    screens = Counter()
    compounds = Counter()
    matched = 0
    finite = 0
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames
        model = find_field(fields, "depmap_id", "ModelID")
        name = find_field(fields, "name", "drug_name", "compound_name")
        auc = find_field(fields, "auc")
        screen = find_field(fields, "screen_id", required=False)
        compound = find_field(fields, "broad_id", required=False)
        for row in reader:
            if (row.get(name) or "").strip().casefold() != drug.casefold():
                continue
            matched += 1
            if compound:
                compounds[row[compound]] += 1
            if screen:
                screens[row[screen]] += 1
            try:
                valid = math.isfinite(float(row[auc]))
            except (ValueError, TypeError):
                valid = False
            if not valid:
                continue
            finite += 1
            key = (row.get(model) or "").strip()
            if key.startswith("ACH-"):
                counts[key] += 1
    return counts, {"drug": drug, "matching_rows": matched, "finite_auc_rows": finite,
                    "rows_with_finite_auc_and_ACH": sum(counts.values()),
                    "models_with_multiple_curves": sum(n > 1 for n in counts.values()),
                    "screen_row_counts": dict(screens), "compound_row_counts": dict(compounds),
                    "id_column": model, "drug_column": name, "endpoint_column": auc}


def main():
    paths = {k: ROOT / v for k, v in FILES.items()}
    missing = [str(p.relative_to(ROOT)) for p in paths.values() if not p.is_file()]
    if missing:
        raise SystemExit("Missing inputs:\n" + "\n".join(missing) + "\nSee data/README.md.")
    provenance = {k: manifest(p) for k, p in paths.items()}
    meta, m_info = read_ids(paths["metadata"])
    expr, e_info = read_ids(paths["expression"], use_default=True)
    resp, r_info = response_ids(paths["response"])
    stages = {"PRISM models with finite trametinib AUC": len(resp),
              "Also in DepMap metadata": len(resp.keys() & meta.keys()),
              "Also in selected expression profiles": len(resp.keys() & meta.keys() & expr.keys())}
    report = {"status": "feasibility estimates only; duplicate/QC decisions pending",
              "metadata": m_info, "expression": e_info, "response": r_info,
              "cohort_counts": stages}
    out = ROOT / "results/audit"
    out.mkdir(parents=True, exist_ok=True)
    (out / "input_manifest.json").write_text(json.dumps(provenance, indent=2) + "\n")
    (out / "feasibility.json").write_text(json.dumps(report, indent=2) + "\n")
    max_count = max(stages.values(), default=0)
    lines = ["# Phase 0 feasibility", "", "Potential unique-model counts; not a curated cohort.", ""]
    for label, n in stages.items():
        bar = "█" * round(30*n/max_count) if max_count else ""
        lines.append(f"- {label}: **{n}** `{bar or '—'}`")
    lines.extend(["", f"Models with multiple finite response curves: {r_info['models_with_multiple_curves']}",
                  f"Expression default-profile flag: {e_info['default_profile_flag']}",
                  "", "Review screen/compound IDs, duplicate curves, lineage coverage, missingness and release documentation before modeling."])
    if not e_info["default_profile_flag"]:
        lines.append("WARNING: no default-profile flag was detected; expression counts may include non-basal profiles.")
    if not r_info["matching_rows"]:
        lines.append("WARNING: no exact drug name match; verify compound names/aliases in source.")
    (out / "feasibility.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
