import sys
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from lock_final_protocol import final_tune
from evaluate_holdout import predict_all,validate_holdout,baseline_predictions,score_predictions

def row(i,fold,y,split="development"):
    return {"ModelID":f"M{i}","PatientID":f"P{i}","lineage":"Lung","split":split,
            "cv_fold":str(fold),"auc":y,"curve_r2":.5}

class FinalTests(unittest.TestCase):
    def test_tuning_rejects_holdout(self):
        rows=[row(i,i%2,.2+i/10) for i in range(6)]
        rows[0]["split"]="holdout"
        with self.assertRaises(ValueError):
            final_tune(np.ones((6,1)),rows,list(range(6)),{"outer_folds":2,"alpha_grid":[1]},None,["expression"])

    def test_prediction_rejects_holdout_labels(self):
        rows=[row(0,0,.2),row(1,1,.4,"holdout")]
        with self.assertRaises(ValueError):
            predict_all(rows,{}, {},1)

    def test_baseline_prediction_label_free(self):
        rows=[row(0,0,.2),row(1,1,.4),{"ModelID":"M2","lineage":"Unknown"}]
        p=baseline_predictions(rows,[0,1],[2])
        self.assertAlmostEqual(p["M2"]["lineage"],.3)

    def test_validate_holdout_roster(self):
        roster=[{"ModelID":"M1","PatientID":"P1","lineage":"Lung","split":"holdout","cv_fold":""}]
        labels=[{**roster[0],"auc":"0.7","curve_r2":"0.4"}]
        self.assertAlmostEqual(validate_holdout(labels,roster)["M1"]["auc"],.7)
        with self.assertRaises(ValueError):
            validate_holdout([{**labels[0],"PatientID":"P2"}],roster)

    def test_matched_comparison_does_not_restrict_primary(self):
        labels={f"M{i}":row(i,0,.1*i,"holdout") for i in range(1,4)}
        pred={"M1":{"mean":.4,"lineage":.3,"expression":.2,"expression_plus_mutation":.1},
              "M2":{"mean":.4,"lineage":.3,"expression":.2},
              "M3":{"mean":.4,"lineage":.3,"expression":.2}}
        locked={"protocol":{},"experiments":{"primary":{"minimum_curve_r2":None}}}
        r=score_predictions(labels,{"primary":pred},locked)["primary"]
        self.assertEqual(r["comparisons"]["primary_expression_vs_lineage"]["n"],3)
        self.assertEqual(r["comparisons"]["expression_plus_mutation_vs_expression"]["n"],1)

    def test_full_prediction_pipeline_with_label_free_synthetic_holdout(self):
        dev=[row(i,i%5,.2+.05*i) for i in range(12)]
        hold=[{"ModelID":"H1","PatientID":"PH1","lineage":"Lung","split":"holdout","cv_fold":""},
              {"ModelID":"H2","PatientID":"PH2","lineage":"Unknown","split":"holdout","cv_fold":""}]
        x=np.arange(14*4,dtype=float).reshape(14,4)
        mut=np.array([[i%2,(i//2)%2] for i in range(14)],dtype=float)
        mut[-1]=np.nan
        blocks={"expression":x,"modules":x,"combined":np.column_stack([x,mut]),
                "complete_mutation":list(range(13)),"module_indices":[[0,1],[2,3]],"n_expression":4}
        names=["expression","lineage_plus_expression","modules","lineage_plus_modules",
               "mutation","lineage_plus_mutation","expression_plus_mutation","lineage_plus_expression_plus_mutation"]
        lock={"experiments":{"primary":{"minimum_curve_r2":None,"development_models":12,
                                        "models":{n:{"alpha":10} for n in names}}}}
        p=predict_all(dev+hold,blocks,lock,12)["primary"]
        self.assertTrue(all(n in p["H1"] for n in names))
        self.assertIn("expression",p["H2"])
        self.assertNotIn("expression_plus_mutation",p["H2"])
        self.assertTrue(p["H2"]["lineage_fallback"])
