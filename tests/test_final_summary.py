"""Synthetic checks for post-evaluation aggregation; no raw data required."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from summarize_final_results import build_summary, MODEL_LIST, COHORTS, COMPARISONS


def fixture():
    assignment = "synthetic"
    data = {source: {"assignment_sha256": assignment,
                     "experiments": {"primary": {"pooled_metrics": {}}}}
            for source in ("baseline", "expression", "pathway", "mutation", "eda")}
    metrics = {}
    for key, _, source in MODEL_LIST:
        data[source]["experiments"]["primary"]["pooled_metrics"][key] = {"n": 354, "rmse": .2}
        metrics[key] = {"n": 88, "rmse": .19}

    def comparison(n):
        return {"n": n, "rmse_improvement": .01,
                "conditional_paired_bootstrap": {
                    "rmse_improvement_95pct_percentile_interval": [-.01, .03]}}

    results = {}
    for (key, _), n in zip(COHORTS, (88, 75, 33)):
        results[key] = {"n": n, "comparisons": {"primary_expression_vs_lineage": comparison(n)}}
    results["primary"].update(groups=87, lineages=17, mutation_complete_n=88,
                              metrics=metrics, predictions_outside_0_1={"expression": 1})
    for key, _ in COMPARISONS:
        results["primary"]["comparisons"][key] = comparison(88)
    data["holdout"] = {"assignment_sha256": assignment, "holdout_outcomes_read": True,
                       "protocol": {"primary_model": "expression", "primary_comparator": "lineage"},
                       "results": results}
    data["pathway"]["config"] = {"modules": {"synthetic": [f"G{i}" for i in range(28)]}}
    data["mutation"].update(panel_feature_presence_counts={"hotspot:G0 (123)": 0,
                                                           "damaging:G0 (123)": 7},
                            coverage={"matched_models": 354})
    data["eda"].update(auc={"median": .8}, auc_exactly_one=100, curve_r2_auc_spearman=-.5)
    return data


class FinalSummaryTests(unittest.TestCase):
    def test_aggregate_and_missing_category(self):
        result = build_summary(fixture())
        self.assertEqual(len(result["models"]), 10)
        self.assertEqual([r["n"] for r in result["primary_sensitivity"]], [88, 75, 33])
        self.assertEqual(result["mutation_panel"][0]["hotspot"], 0)
        self.assertEqual(result["mutation_panel"][0]["damaging"], 7)
        self.assertIsNone(result["mutation_panel"][1]["hotspot"])

    def test_reject_split_mismatch(self):
        data = fixture()
        data["pathway"]["assignment_sha256"] = "different"
        with self.assertRaises(ValueError):
            build_summary(data)

    def test_reject_incomplete_evaluation_and_coverage(self):
        data = fixture()
        data["holdout"]["holdout_outcomes_read"] = False
        with self.assertRaises(ValueError):
            build_summary(data)
        data = fixture()
        data["holdout"]["results"]["primary"]["mutation_complete_n"] = 87
        with self.assertRaises(ValueError):
            build_summary(data)
