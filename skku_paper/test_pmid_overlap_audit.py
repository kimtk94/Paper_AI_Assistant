import json
import unittest
from pmid_overlap_audit import parse_ids,summarize

def raw(count,ids):
    return json.dumps({"esearchresult":{"count":str(count),"idlist":ids,"querytranslation":"q"}}).encode()

class OverlapTests(unittest.TestCase):
    def test_complete(self):
        self.assertEqual(parse_ids(raw(2,["1","2"]))[0],{"1","2"})
    def test_truncated(self):
        with self.assertRaises(ValueError): parse_ids(raw(3,["1","2"]))
    def test_duplicate(self):
        with self.assertRaises(ValueError): parse_ids(raw(2,["1","1"]))
    def test_invalid(self):
        with self.assertRaises(ValueError): parse_ids(raw(1,["x"]))
    def test_overlap(self):
        a={"2020":{"1","2"},"2021":{"2","3"},"2022":{"2","4"}}
        b={"2020_2021":{"1","2","3"},"2022_2022":{"2","4"}}
        r=summarize(a,b,4,4)
        self.assertEqual((r["duplicate_pmids"],r["extra_annual_memberships"],r["status"]),(1,2,"OVERLAP_RECONCILED"))
    def test_drift(self):
        self.assertEqual(summarize({"2020":{"1"}},{"b":{"1"}},1,2)["status"],"HOLD_UNRECONCILED")
    def test_equal_counts_wrong_membership(self):
        self.assertEqual(summarize({"2020":{"1"}},{"b":{"2"}},1,1)["status"],"HOLD_UNRECONCILED")
    def test_count_mismatch(self):
        self.assertEqual(summarize({"2020":{"1"}},{"b":{"1"}},2,2)["status"],"HOLD_UNRECONCILED")
