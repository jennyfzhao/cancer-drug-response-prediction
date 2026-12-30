import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from run_pathway_modules import map_modules,module_scores,make_prepare

class ModuleTests(unittest.TestCase):
    def test_exact_mapping_and_reject_missing(self):
        self.assertEqual(map_modules(["A (1)","B (2)"],{"panel":["B","A"]}),{"panel":[1,0]})
        with self.assertRaises(ValueError):
            map_modules(["A (1)","A (2)"],{"panel":["A"]})
        with self.assertRaises(ValueError):
            map_modules(["A (1)"],{"panel":["B"]})

    def test_train_only_scale_and_constant_gene(self):
        tr=np.array([[1.,9.],[3.,9.]])
        va=np.array([[5.,999.]])
        a,b=module_scores(tr,va,[[0,1]])
        np.testing.assert_allclose(a[:,0],[-.5,.5])
        np.testing.assert_allclose(b[:,0],[1.5])

    def test_group_leakage(self):
        rows=[{"PatientID":"P","auc":.1,"lineage":"L"},{"PatientID":"P","auc":.8,"lineage":"L"}]
        with self.assertRaises(ValueError):
            make_prepare([[0]])(np.array([[1.],[2.]]),rows,[0],[1],{})
