import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from freeze_cohort import allocate_groups, validate_assignments


class SplitTests(unittest.TestCase):
    def setUp(self):
        self.groups = {f"M{i}": f"P{i//2}" for i in range(40)}

    def test_reproducibility_and_group_integrity(self):
        assigned = allocate_groups(self.groups, "42", 0.2, 5)
        self.assertEqual(assigned, allocate_groups(dict(reversed(list(self.groups.items()))), "42", 0.2, 5))
        validate_assignments(self.groups, assigned, 5)
        self.assertEqual(sum(s == "holdout" for s, _ in assigned.values()), 4)
        for i in range(0, 40, 2):
            self.assertEqual(assigned[self.groups[f"M{i}"]], assigned[self.groups[f"M{i+1}"]])
        self.assertEqual({f for s, f in assigned.values() if s == "development"}, set(range(5)))

    def test_missing_group_is_rejected(self):
        with self.assertRaises(ValueError):
            allocate_groups(dict(self.groups, missing=""), "42", 0.2, 5)

    def test_insufficient_groups_is_rejected(self):
        with self.assertRaises(ValueError):
            allocate_groups({"M1": "P1", "M2": "P2"}, "42", 0.2, 5)

    def test_invalid_assignments_detected(self):
        with self.assertRaises(ValueError):
            validate_assignments(self.groups, {"P0": ("holdout", None)}, 5)
