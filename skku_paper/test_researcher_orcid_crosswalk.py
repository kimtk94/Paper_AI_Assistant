import unittest
from researcher_orcid_crosswalk import crosswalk
OID="0000-0002-1825-0097"
C={OID:{"identity_status":"ORCID_SOURCE_CANDIDATE","skku_occurrences":"1"}}

class CrosswalkTests(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(crosswalk([("a","A",OID)],C,{OID:{"a"}})[0]["status"],"EXACT_ORCID_NAME_CANDIDATE")
    def test_name_variant(self):
        self.assertEqual(crosswalk([("a","B",OID)],C,{OID:{"a"}})[0]["status"],"HOLD_NAME_VARIANT")
    def test_duplicate(self):
        rows=crosswalk([("a","A",OID),("b","A",OID)],C,{OID:{"a"}})
        self.assertTrue(all(r["status"]=="HOLD_DUPLICATE_SOURCE_ORCID" for r in rows))
    def test_no_name_only(self):
        self.assertEqual(crosswalk([("a","A",None)],C,{OID:{"a"}})[0]["status"],"NO_ORCID")
