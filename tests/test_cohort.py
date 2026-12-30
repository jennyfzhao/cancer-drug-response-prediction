import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from audit_cohort import audit, eligibility


def model(**updates):
    result = dict(ModelType="Cell Line", OncotreePrimaryDisease="Lung Cancer",
                  OncotreeCode="LUAD", DepmapModelType="LUAD", OncotreeLineage="Lung", EngineeredModel="", PatientID="P1")
    result.update(updates)
    return result


class CohortTests(unittest.TestCase):
    def test_eligibility(self):
        self.assertIsNone(eligibility(model(), 1))
        self.assertEqual(eligibility(model(), 2), "missing_or_nonunique_default_expression")
        self.assertEqual(eligibility(model(OncotreePrimaryDisease="Non-Cancerous"), 1), "non_cancerous")
        self.assertEqual(eligibility(model(ModelType="Organoid"), 1), "not_cell_line")
        self.assertEqual(eligibility(model(DepmapModelType=""), 1), "ambiguous_cancer_annotation")
        self.assertIsNone(eligibility(model(OncotreeCode=""), 1))
        self.assertEqual(eligibility(model(EngineeredModel="drug adapted"), 1), "engineered_model")

    def test_threshold_audit(self):
        rows = {"a": {"auc": 0.2, "r2": 0.8}, "b": {"auc": 0.9, "r2": 0.1},
                "c": {"auc": 0.6, "r2": None}, "d": {"auc": 0.7, "r2": 0.9}}
        meta = {"a": model(), "b": model(), "c": model(PatientID=""),
                "d": model(OncotreePrimaryDisease="Non-Cancerous")}
        result = audit(rows, meta, dict.fromkeys(rows, 1))
        self.assertEqual(result["candidate_models"], 3)
        self.assertEqual(result["exclusions_first_reason"], {"non_cancerous": 1})
        self.assertEqual(result["missing_curve_r2"], 1)
        self.assertEqual(result["patient_ids_with_multiple_models"], 1)
        self.assertEqual(result["models_missing_patient_id"], 1)
        self.assertEqual([x["models_retained"] for x in result["fit_threshold_sensitivity"]], [2, 1, 1, 1])
