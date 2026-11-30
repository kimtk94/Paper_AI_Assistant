import unittest
from unittest.mock import patch
import pubmed_expand_10000 as m

class ExpansionTests(unittest.TestCase):
    def test_plan_excludes_all_previous_pmids(self):
        rows={str(i):["2020"] for i in range(1,10001)}
        excluded={str(i) for i in range(1,5001)}
        plan=m.make_plan(rows,excluded)
        self.assertEqual(len(plan),5000)
        self.assertEqual(set(plan),set(rows)-excluded)
        self.assertEqual(plan,m.make_plan(rows,excluded))

    def test_insufficient_population_fails(self):
        with self.assertRaises(Exception):
            m.make_plan({"1":["2020"]},set())

    def test_bounds(self):
        self.assertEqual(m.TARGET-m.PRIOR,5000)
        self.assertEqual(m.BATCH,25)
