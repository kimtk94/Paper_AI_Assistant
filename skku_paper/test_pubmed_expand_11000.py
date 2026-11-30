import unittest
from pubmed_expand_11000 import plan_next

class PlanTests(unittest.TestCase):
    def test_disjoint_deterministic(self):
        rows={str(i):["2025"] for i in range(1,2001)}
        excluded={str(i) for i in range(1,1001)}
        a=plan_next(rows,excluded)
        self.assertEqual(len(a),1000)
        self.assertFalse(set(a)&excluded)
        self.assertEqual(a,plan_next(dict(reversed(list(rows.items()))),excluded))
    def test_insufficient(self):
        with self.assertRaises(ValueError):
            plan_next({"1":["2025"]},{"1"},1)
