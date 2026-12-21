"""Run with python -m unittest discover -s tests -p extended.py."""
import unittest
import numpy as np
from sklearn.metrics import auc, roc_auc_score
from scripts.extended import map_contacts, median_roc, mutual_information


class Metrics(unittest.TestCase):
    def test_gaps(self):
        i,j = np.triu_indices(5,1)
        matrix = np.arange(9).reshape(3,3)
        actual = map_contacts("-AC-D",matrix,i,j)
        expected = np.full(10,np.nan)
        expected[[4,6,8]] = [1,2,5]
        np.testing.assert_allclose(actual,expected)

    def test_information(self):
        scores = mutual_information(["AA-","AC-","CA-","CC-"],[0,1],[1,2])
        np.testing.assert_allclose(scores,0)
        np.testing.assert_allclose(mutual_information(["AA","CC"],[0],[1]),np.log(2))

    def test_cutoffs(self):
        y = np.array([True,False,True,False])
        s = np.array([[1,1,1,0],[0,1,0,0],[1,0,1,1]],float)
        roc = median_roc(y,s)
        for row in roc.itertuples():
            predicted = s>=row.min_score
            self.assertEqual(row.fpr,np.median(predicted[:,~y].mean(axis=1)))
            self.assertEqual(row.tpr,np.median(predicted[:,y].mean(axis=1)))
        for scores in s:
            single = median_roc(y,scores[None,:])
            self.assertAlmostEqual(auc(single.fpr,single.tpr),roc_auc_score(y,scores))
