import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from explore_response import bin_counts, summarize_development, validate_development


class EDATests(unittest.TestCase):
    def test_histogram_includes_upper_edge(self):
        self.assertEqual(bin_counts([0, .1, .11, .99, 1], [0, .1, .5, 1]), [1, 2, 2])
        with self.assertRaises(ValueError):
            bin_counts([1.1], [0, 1])

    def test_reject_non_development_rows(self):
        row = dict(ModelID="M1", PatientID="P1", lineage="Lung", split="development",
                   cv_fold="0", auc="0.8", curve_r2="0.2")
        self.assertEqual(validate_development([row], [row])[0]["auc"], .8)
        with self.assertRaises(ValueError):
            validate_development([{**row, "split": "holdout"}], [row])
        with self.assertRaises(ValueError):
            validate_development([row, row], [row])

    def test_small_lineages_suppressed(self):
        rows = [dict(ModelID=f"M{i}", PatientID=f"P{i}", lineage="Lung", auc=.5+i/10,
                     curve_r2=.4) for i in range(5)]
        rows.append(dict(ModelID="M6", PatientID="P6", lineage="Rare", auc=1, curve_r2=.1))
        result = summarize_development(rows)
        self.assertEqual(result["lineage"]["Rare"], {"n": 1})
        self.assertEqual(result["lineage"]["Lung"]["n"], 5)
        self.assertEqual(sum(result["histogram"]["counts"]), 6)
        self.assertEqual(result["auc_exactly_one"], 1)
