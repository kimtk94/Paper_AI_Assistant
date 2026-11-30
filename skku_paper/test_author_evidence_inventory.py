import json,unittest
from author_evidence_inventory import orcid,classify

def row(p,o,name,ids,aff=True):
    return (p,o,name,json.dumps(["Sungkyunkwan University"] if aff else ["Samsung Medical Center"]),json.dumps([{"source":"ORCID","value":i} for i in ids]),int(aff),"IN_SCOPE_ELECTRONIC")

class EvidenceTests(unittest.TestCase):
    def test_orcid_checksum(self):
        self.assertEqual(orcid("https://orcid.org/0000-0002-1825-0097"),"0000-0002-1825-0097")
        self.assertIsNone(orcid("0000-0002-1825-0098"))
    def test_no_name_merge(self):
        e,c=classify([row("p1",1,"Same",[]),row("p2",1,"Same",[])])
        self.assertEqual(len(e),2);self.assertEqual(c,[])
    def test_conflict(self):
        e,c=classify([row("p1",1,"A",["0000-0002-1825-0097"]),row("p2",1,"B",["0000-0002-1825-0097"])])
        self.assertTrue(c[0]["identity_status"].startswith("HOLD"))
    def test_hospital_not_auto_skku(self):
        e,c=classify([row("p1",1,"A",[],False)])
        self.assertEqual(e[0]["explicit_skku"],0)
    def test_duplicate_paper_conflict(self):
        e,c=classify([row("p1",1,"A",["0000-0002-1825-0097"]),row("p1",2,"A",["0000-0002-1825-0097"])])
        self.assertTrue(c[0]["identity_status"].startswith("HOLD"))
