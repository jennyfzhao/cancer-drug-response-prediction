import importlib.util
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from audit_screens import ranks, pearson, numeric


class ScreenAuditTests(unittest.TestCase):
    def test_average_tie_ranks(self):
        self.assertEqual(ranks([3, 1, 1, 2]), [4, 1.5, 1.5, 3])

    def test_correlation(self):
        self.assertAlmostEqual(pearson([1, 2, 3], [3, 2, 1]), -1)

    def test_finite(self):
        self.assertIsNone(numeric("nan"))
        self.assertEqual(numeric("0.4"), 0.4)
