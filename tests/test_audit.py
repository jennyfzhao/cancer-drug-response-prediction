import tempfile
import unittest
from pathlib import Path
from src.audit_inputs import find_field, read_ids, response_ids


class AuditTests(unittest.TestCase):
    def test_schema(self):
        self.assertEqual(find_field([" ModelID "], "modelid"), " ModelID ")
        with self.assertRaises(ValueError):
            find_field(["wrong"], "ModelID")

    def test_default_expression_selection(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "expression.csv"
            p.write_text("ModelID,IsDefaultEntryForModel,KRAS\nACH-1,true,2\nACH-1,false,3\nACH-2,true,4\n")
            counts, info = read_ids(p, use_default=True)
            self.assertEqual(dict(counts), {"ACH-1": 1, "ACH-2": 1})
            self.assertEqual(info["models_with_multiple_rows"], 0)

    def test_drug_and_finite_auc(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "response.csv"
            p.write_text("depmap_id,name,auc,screen_id,broad_id\nACH-1,Trametinib,0.2,s1,d1\nACH-1,trametinib,0.5,s1,d1\nACH-2,trametinib,NaN,s1,d1\nACH-3,other,0.6,s2,d2\n")
            counts, info = response_ids(p)
            self.assertEqual(dict(counts), {"ACH-1": 2})
            self.assertEqual(info["matching_rows"], 3)
            self.assertEqual(info["models_with_multiple_curves"], 1)


if __name__ == "__main__":
    unittest.main()
