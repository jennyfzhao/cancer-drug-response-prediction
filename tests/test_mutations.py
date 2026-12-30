import csv
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from run_mutations import genotype,load_mutation_matrix,mutation_features,filter_mutations,META

class MutationTests(unittest.TestCase):
    def test_genotype_and_missing(self):
        self.assertEqual(genotype("2.0"),2)
        self.assertTrue(np.isnan(genotype("NA")))
        with self.assertRaises(ValueError):
            genotype("3")

    def test_mapping_no_absent_gene_as_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"matrix.csv"
            with p.open("w",newline="") as f:
                w=csv.writer(f)
                w.writerows([META+["A (1)","B (2)","Other (Unknown)"],
                             ["0","S1","M1","C1","Yes","Yes","2","NA","0"]])
            values,seq,cov=load_mutation_matrix(p,["M1"],["A (1)","C (3)"],{"M1":("S1","C1","wgs")})
            self.assertEqual(values["M1"].tolist(),[1])
            self.assertEqual(cov["absent_panel_genes"],["C (3)"])
            self.assertEqual(cov["genotype_counts_development"]["missing"],1)
            self.assertEqual(cov["unknown_entrez_gene_columns"],1)
            with self.assertRaises(ValueError):
                load_mutation_matrix(p,["M1"],["A (1)"],{"M1":("S2","C1","wgs")})

    def test_matched_profiles_and_missing_calls(self):
        x={"M1":np.array([1.]),"M2":np.array([np.nan])}
        y={"M1":np.array([0.]),"M2":np.array([1.])}
        ids,z=mutation_features(x,y,{"M1":"S1","M2":"S2"},{"M1":"S1","M2":"S2"},["M1","M2"])
        self.assertEqual(ids,["M1"])
        self.assertEqual(z.tolist(),[[1.,0.]])
        with self.assertRaises(ValueError):
            mutation_features(x,y,{"M1":"S1"},{"M1":"S3"},["M1"])

    def test_prevalence_training_only(self):
        a=np.array([[0,0,1],[1,0,1],[0,0,1],[1,0,1]])
        b=np.array([[1,1,0]])
        tr,va,k=filter_mutations(a,b,{"min_training_positive":2,"min_training_negative":2})
        self.assertEqual(k.tolist(),[0])
        self.assertEqual(va.tolist(),[[1]])
