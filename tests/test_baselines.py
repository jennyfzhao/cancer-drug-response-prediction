import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from run_baselines import evaluate, fit_predict, metrics, paired_bootstrap


def row(i, fold, auc, lineage="lung", group=None, r2=.8):
    return dict(ModelID=f"M{i}", PatientID=group or f"P{i}", cv_fold=str(fold),
                lineage=lineage, auc=auc, curve_r2=r2)


class BaselineTests(unittest.TestCase):
    def test_train_only_mean_and_unseen_lineage(self):
        train = [row(1,0,.2), row(2,0,.4), row(3,0,.9,"skin")]
        val = [row(4,1,.99), row(5,1,.1,"rare")]
        pred = fit_predict(train,val)
        self.assertAlmostEqual(pred[0]["mean"],.5)
        self.assertAlmostEqual(pred[0]["lineage_prediction"],.3)
        self.assertAlmostEqual(pred[1]["lineage_prediction"],.5)
        self.assertTrue(pred[1]["lineage_fallback"])

    def test_metric_conventions(self):
        m = metrics([0,1],[.5,.5])
        self.assertAlmostEqual(m["rmse"],.5)
        self.assertAlmostEqual(m["mae"],.5)
        self.assertEqual(m["r2"],0)
        self.assertIsNone(m["spearman"])
        self.assertIsNone(metrics([1,1],[0,1])["r2"])

    def test_group_leakage_rejected(self):
        with self.assertRaises(ValueError):
            fit_predict([row(1,0,.2,group="shared")],[row(2,1,.9,group="shared")])

    def test_oof_and_quality_subset(self):
        rows = [row(i, i%2, (i%4)/4, r2=.2 if i==0 else .8) for i in range(8)]
        result, predictions = evaluate(rows,2,.5)
        self.assertEqual(len(predictions),7)
        self.assertEqual(len({p["ModelID"] for p in predictions}),7)
        self.assertNotIn("M0",{p["ModelID"] for p in predictions})
        self.assertEqual(result["pooled_metrics"]["mean"]["n"],7)
        self.assertEqual(paired_bootstrap(predictions,20,1),paired_bootstrap(predictions,20,1))
