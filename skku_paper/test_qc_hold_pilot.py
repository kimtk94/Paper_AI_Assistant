import unittest
from qc_hold_pilot import alias_candidate,decision,selection
class HoldTests(unittest.TestCase):
    def test_alias(self):
        r={"pmid":"42","doi":"10.1234/a","title":"Test title."}
        l={"paper_id":"OA","pmid":None,"doi":"10.1234/A","title":"Test title"}
        self.assertTrue(alias_candidate(r,[l]))
        self.assertFalse(alias_candidate(r,[dict(l,pmid="43")]))
        self.assertFalse(alias_candidate(r,[l,dict(l,paper_id="other")]))
    def test_decision(self):
        r={"date_status":"IN_SCOPE_ELECTRONIC","source_status":"HOLD_EXISTING_CATALOG_DOI"}
        self.assertEqual(decision(r,"PUBLISHER_DOI_TITLE_ONLY",True),"HOLD_EXTERNAL_EVIDENCE_INCOMPLETE")
        self.assertEqual(decision(r,"PUBLISHER_DOI_TITLE_EXPLICIT_SKKU",True),"ALIAS_LINK_CANDIDATE")
        self.assertEqual(decision(dict(r,date_status="HOLD_BOUNDARY_CONFLICT"),"PUBLISHER_DOI_TITLE_EXPLICIT_SKKU",True),"HOLD_DATE_POLICY")
    def test_bounded(self):
        rows=[{"pmid":str(i),"doi":"10.1234/a","source_status":"HOLD_AFFILIATION_UNCONFIRMED","disposition":"HOLD_SOURCE"} for i in range(1,50)]
        self.assertEqual(len(selection(rows)),12)
