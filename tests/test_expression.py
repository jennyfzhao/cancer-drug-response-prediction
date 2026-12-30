import csv
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from run_expression import load_expression, select_impute, center_features, ridge_predict, META, prepare_fold, tune_alphas


class ExpressionTests(unittest.TestCase):
    def test_default_profile_and_order(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/"expr.csv"
            with p.open("w",newline="") as f:
                w=csv.writer(f)
                w.writerows([META+["A (1)","B (2)"],["0","s","c","M1","True","False","99","99"],
                             ["1","s","c","M1","True","True","1","2"],
                             ["2","s","c","M2","True","True","3","NA"]])
            x,g=load_expression(p,["M2","M1"])
            self.assertEqual(g,["A (1)","B (2)"])
            self.assertEqual(x[0,0],3)
            self.assertTrue(np.isnan(x[0,1]))
            self.assertEqual(x[1,0],1)
            with self.assertRaises(ValueError):
                load_expression(p,["unknown"])

    def test_training_only_gene_selection(self):
        train=np.array([[1.,5.,2.],[2.,5.,4.],[3.,5.,6.]])
        val=np.array([[99.,10000.,np.nan]])
        a,b,selected=select_impute(train,val,1,.8)
        self.assertEqual(selected.tolist(),[2])
        self.assertEqual(b[0,0],4.)

    def test_lineage_centering_and_unseen(self):
        x=np.array([[1.],[3.],[10.],[12.]])
        y=np.array([.2,.4,.8,1.])
        a,b,r,offset=center_features(x,np.array([[2.],[6.]]),y,np.array(["A","A","B","B"]),np.array(["A","C"]),True)
        np.testing.assert_allclose(r,[-.1,.1,-.1,.1])
        np.testing.assert_allclose(offset,[.3,.6])
        self.assertEqual(len(ridge_predict((a,b,r,offset),1)),2)

    def test_group_leakage_rejected(self):
        x=np.array([[1.],[2.]])
        rows=[{"PatientID":"P","auc":.1,"lineage":"A"},{"PatientID":"P","auc":.2,"lineage":"A"}]
        with self.assertRaises(ValueError):
            prepare_fold(x,rows,[0],[1],{"max_genes":1,"minimum_training_observed_fraction":.8})

    def test_outer_validation_labels_do_not_affect_inner_tuning(self):
        rows=[{"PatientID":str(i),"auc":i/10,"lineage":"A","cv_fold":str(i%3)} for i in range(9)]
        x=np.arange(18,dtype=float).reshape(9,2)
        outer_train=[i for i in range(9) if i%3!=0]
        cfg={"outer_folds":3,"alpha_grid":[1,10],"max_genes":2,"minimum_training_observed_fraction":.8}
        before=tune_alphas(x,rows,outer_train,cfg)
        for i in range(0,9,3):
            rows[i]["auc"]=-999
        self.assertEqual(before,tune_alphas(x,rows,outer_train,cfg))
