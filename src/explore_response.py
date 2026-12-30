"""Development-only descriptive analysis of fitted trametinib response.

No holdout labels, model training or individual model values are exported.
"""
import csv
import hashlib
import json
import math
import os
from collections import defaultdict

from audit_cohort import describe
from audit_inputs import ROOT
from audit_screens import pearson, ranks

MIN_LINEAGE_MODELS = 5
BINS = [i / 10 for i in range(11)]
QUALITY_BOUNDS = [float("-inf"), 0, 0.25, 0.5, 0.75, float("inf")]
QUALITY_LABELS = ["< 0", "0–<0.25", "0.25–<0.50", "0.50–<0.75", "≥ 0.75"]
ID_FIELDS = ("ModelID", "PatientID", "lineage", "split", "cv_fold")


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def validate_development(rows, assignments):
    expected = {r["ModelID"]: tuple(r[k] for k in ID_FIELDS)
                for r in assignments if r["split"] == "development"}
    actual = {r["ModelID"]: tuple(r[k] for k in ID_FIELDS) for r in rows}
    if len(actual) != len(rows) or actual != expected:
        raise ValueError("Development data do not match the frozen development assignments")
    clean = []
    for r in rows:
        if r["split"] != "development":
            raise ValueError("Non-development row in EDA")
        auc = float(r["auc"])
        r2 = float(r["curve_r2"]) if r["curve_r2"].strip() else None
        if not math.isfinite(auc) or not 0 <= auc <= 1:
            raise ValueError("Unexpected fitted AUC outside observed 0–1 range; review input")
        if r2 is not None and not math.isfinite(r2):
            raise ValueError("Nonfinite curve R²")
        clean.append({**r, "auc": auc, "curve_r2": r2})
    return clean


def bin_counts(values, edges):
    counts = [0] * (len(edges) - 1)
    for value in values:
        for i, (lo, hi) in enumerate(zip(edges, edges[1:])):
            if lo <= value < hi or (i == len(counts)-1 and value == hi):
                counts[i] += 1
                break
        else:
            raise ValueError("Value outside histogram bins")
    return counts


def summarize_development(rows):
    auc = [r["auc"] for r in rows]
    lineage = defaultdict(list)
    for row in rows:
        lineage[row["lineage"]].append(row["auc"])
    paired = [(r["curve_r2"], r["auc"]) for r in rows if r["curve_r2"] is not None]
    quality = []
    for name, lo, hi in zip(QUALITY_LABELS, QUALITY_BOUNDS, QUALITY_BOUNDS[1:]):
        values = [a for q, a in paired if lo <= q < hi]
        quality.append({"label": name, "auc": describe(values) if len(values) >= 5 else {"n": len(values)}})
    return {"partition": "development", "models": len(rows),
            "patient_sample_groups": len({r["PatientID"] for r in rows}),
            "auc": describe(auc), "auc_exactly_one": sum(x == 1 for x in auc),
            "auc_at_least_0_95": sum(x >= 0.95 for x in auc),
            "histogram": {"edges": BINS, "counts": bin_counts(auc, BINS)},
            "lineage": {k: describe(v) if len(v) >= MIN_LINEAGE_MODELS else {"n": len(v)}
                        for k, v in sorted(lineage.items())},
            "minimum_lineage_n_for_summary": MIN_LINEAGE_MODELS,
            "curve_fit_quality": quality,
            "curve_r2_auc_spearman": pearson(ranks([q for q, _ in paired]), ranks([a for _, a in paired])),
            "missing_curve_r2": len(rows) - len(paired)}


def make_figures(report, directory):
    os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "data/processed/.matplotlib"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "figure.facecolor": "white",
                         "axes.labelcolor": "#263648", "text.color": "#263648",
                         "axes.edgecolor": "#9aa8b5", "xtick.color": "#263648", "ytick.color": "#263648"})
    directory.mkdir(parents=True, exist_ok=True)
    blue, teal = "#316b95", "#137e80"

    def save(fig, filename):
        fig.savefig(directory / filename, dpi=200, bbox_inches="tight", facecolor="white")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.3, 4.5), layout="constrained")
    hist = report["histogram"]
    ax.bar(hist["edges"][:-1], hist["counts"], width=0.1, align="edge",
           color=blue, edgecolor="white", linewidth=1.4)
    median = report["auc"]["median"]
    ax.axvline(median, color="#b75436", linewidth=2, linestyle="--", label=f"Median AUC = {median:.3f}")
    ax.set(xlabel="Fitted viability AUC (lower = greater in-vitro sensitivity)",
           ylabel="Development cell lines", xlim=(0, 1.015),
           title="Trametinib response distribution")
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)
    ax.text(0.01, 0.97, f"n = {report['models']} • MTS010 • development only",
            transform=ax.transAxes, va="top", ha="left", fontsize=10,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 2})
    ax.legend(loc="upper left", bbox_to_anchor=(0, 0.86), frameon=False)
    save(fig, "eda_auc_distribution.png")

    groups = [(k,d) for k,d in report["lineage"].items() if "median" in d]
    groups.sort(key=lambda t: t[1]["median"])
    fig, ax = plt.subplots(figsize=(9.4, max(5.2, 0.36*len(groups)+1.8)), layout="constrained")
    for i, (label, d) in enumerate(groups):
        ax.hlines(i, d["q1"], d["q3"], color=teal, linewidth=4, alpha=.8)
        ax.scatter(d["median"], i, s=50, color="#164b62", edgecolors="white", zorder=3)
    ax.set_yticks(range(len(groups)), [f"{k}  (n={d['n']})" for k,d in groups])
    ax.invert_yaxis()
    ax.axvline(median, color="#b75436", linestyle="--", linewidth=1.5)
    ax.set(xlim=(0, 1.025), xlabel="Fitted viability AUC (median and interquartile range)",
           title="Response varies across represented cancer lineages")
    ax.xaxis.set_major_locator(MultipleLocator(.2))
    ax.grid(axis="x", alpha=.2)
    ax.set_axisbelow(True)
    ax.text(0, -0.10, f"Development only • lineages with ≥{MIN_LINEAGE_MODELS} models • dashed line = overall median",
            transform=ax.transAxes, fontsize=9)
    save(fig, "eda_lineage_response.png")

    strata = [(d["label"],d["auc"]) for d in report["curve_fit_quality"] if "median" in d["auc"]]
    fig, ax = plt.subplots(figsize=(8.3, 4.6), layout="constrained")
    for i, (label,d) in enumerate(strata):
        ax.vlines(i,d["q1"],d["q3"],color=teal,linewidth=5,alpha=.8)
        ax.scatter(i,d["median"],s=64,color="#164b62",edgecolors="white",zorder=3)
    ax.axhline(median,color="#b75436",linestyle="--",linewidth=1.5)
    ax.set_xticks(range(len(strata)),[f"{label}\n(n={d['n']})" for label,d in strata])
    ax.set(ylim=(0,1.04), xlabel="Dose-response curve-fit R² stratum",
           ylabel="Fitted viability AUC", title="Curve-fit filtering is associated with response")
    ax.grid(axis="y",alpha=.2)
    ax.set_axisbelow(True)
    ax.text(0,-.23,"Development only • median and interquartile range • dashed line = overall median",
            transform=ax.transAxes,fontsize=9)
    save(fig, "eda_curve_quality_response.png")
    return matplotlib.__version__


def main():
    processed = ROOT / "data/processed/cohort_v1"
    lock = json.loads((ROOT / "results/audit/split_v1.json").read_text())
    path = processed / "assignments.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != lock["assignment_sha256"]:
        raise ValueError("Frozen assignments checksum mismatch")
    rows = validate_development(read_rows(processed / "development.csv"), read_rows(path))
    if len(rows) != lock["development"]["models"]:
        raise ValueError("Unexpected development count")
    report = summarize_development(rows)
    report["assignment_sha256"] = lock["assignment_sha256"]
    report["matplotlib_version"] = make_figures(report, ROOT / "results/figures")
    out = ROOT / "results/eda"
    out.mkdir(parents=True, exist_ok=True)
    (out / "development_response.json").write_text(json.dumps(report, indent=2) + "\n")
    d = report["auc"]
    lines = ["# Development-only exploratory response analysis", "",
             "Screen: MTS010. Endpoint: fitted trametinib viability AUC. Only development outcomes were analyzed. Individual model values are not exported; no holdout labels were read.", "",
             f"- Models: {report['models']} ({report['patient_sample_groups']} patient/sample groups)",
             f"- AUC median: {d['median']:.3f}; IQR: {d['q1']:.3f}–{d['q3']:.3f}",
             f"- AUC ≥0.95: {report['auc_at_least_0_95']}/{report['models']} ({100*report['auc_at_least_0_95']/report['models']:.1f}%)",
             f"- AUC exactly 1: {report['auc_exactly_one']}/{report['models']}",
             f"- Spearman correlation, fitted AUC vs curve-fit R²: {report['curve_r2_auc_spearman']:.3f}",
             "", "## Lineage summaries", "", "| Lineage | N | Q1 | Median | Q3 |", "|---|---:|---:|---:|---:|"]
    for k, d in sorted(report["lineage"].items(), key=lambda x: (x[1].get("median",2),x[0])):
        vals = [f"{d[q]:.3f}" if q in d else "—" for q in ("q1","median","q3")]
        lines.append(f"| {k} | {d['n']} | " + " | ".join(vals) + " |")
    lines += ["", "AUC summaries for lineages with fewer than five models are suppressed; all models remain in the analysis cohort.", "",
              "## Response by curve-fit quality", "", "| Curve R² stratum | N | Q1 | Median | Q3 |", "|---|---:|---:|---:|---:|"]
    for item in report["curve_fit_quality"]:
        d = item["auc"]
        vals = [f"{d[q]:.3f}" if q in d else "—" for q in ("q1","median","q3")]
        lines.append(f"| {item['label']} | {d['n']} | " + " | ".join(vals) + " |")
    lines += ["", "## Figures", "",
              "![AUC distribution](../figures/eda_auc_distribution.png)", "",
              "![Lineage response medians and IQRs](../figures/eda_lineage_response.png)", "",
              "![Response by curve-fit quality](../figures/eda_curve_quality_response.png)", "",
              "## Interpretation", "",
              "AUC is a continuous fitted in-vitro response endpoint, not a clinical outcome. Lower AUC is interpreted as greater sensitivity over the assayed range. Values near 1 are concentrated at the upper end of the observed range; this is not a validated binary response cutoff.", "",
              "Lineage summaries describe the observed development models, not causal effects or estimates of patient response. Sample sizes and shared tissue-sample groups limit inference. Curve-fit R² is a quality descriptor, not predictive R²; association with AUC motivates the frozen sensitivity analyses, not exclusion or adding fit quality as a predictor.", "",
              "Next: evaluate the development-fold mean and lineage baselines. Keep the existing holdout closed."]
    (out / "development_response.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:lines.index("## Figures")]))


if __name__ == "__main__":
    main()
