import unittest
from qc_affiliation_remaining import remaining,selection
class RemainingTests(unittest.TestCase):
    def test_remaining(self):
        rows=[{"pmid":str(i),"doi":"10.1234/a","source_status":"HOLD_AFFILIATION_UNCONFIRMED","disposition":"HOLD_SOURCE"} for i in range(1,49)]
        prior={r["pmid"] for r in selection(rows)}
        self.assertEqual(len(remaining(rows,prior)),36)
        self.assertFalse(prior & {r["pmid"] for r in remaining(rows,prior)})
        with self.assertRaises(ValueError):remaining(rows,set())
