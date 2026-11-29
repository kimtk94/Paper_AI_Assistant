import unittest
from pubmed_external_qc import crossref,europe,explicit

class ExternalQCTest(unittest.TestCase):
    def setUp(self):
        self.row={"pmid":"123","doi":"10.1234/test","title":"A research paper"}
    def cr(self,aff=None,doi="10.1234/test",title="A research paper"):
        return {"message":{"DOI":doi,"title":[title],"author":[{"family":"Kim","affiliation":aff or []}]}}
    def ep(self,aff=None,pmid="123",doi="10.1234/test",title="A research paper",source="MED"):
        return {"resultList":{"result":[{"source":source,"pmid":pmid,"doi":doi,"title":title,"authorList":{"author":[{"fullName":"Kim","authorAffiliationDetailsList":{"authorAffiliation":aff or []}}]}}]}}
    def test_crossref_aff(self):
        self.assertEqual(crossref(self.row,self.cr([{"name":"Sungkyunkwan University"}]))[0],"PUBLISHER_DOI_TITLE_EXPLICIT_SKKU")
    def test_hospital_only(self):
        self.assertEqual(crossref(self.row,self.cr([{"name":"Samsung Medical Center"}]))[0],"PUBLISHER_DOI_TITLE_ONLY")
    def test_crossref_mismatch(self):
        self.assertEqual(crossref(self.row,self.cr(doi="10.1234/other"))[0],"HOLD_DOI_MISMATCH")
        self.assertEqual(crossref(self.row,self.cr(title="Different"))[0],"HOLD_TITLE_MISMATCH")
    def test_europe_mirror(self):
        self.assertEqual(europe(self.row,self.ep([{"affiliation":"Sung Kyun Kwan University"}]))[0],"MED_MIRROR_ID_TITLE_SKKU")
    def test_europe_source(self):
        self.assertEqual(europe(self.row,self.ep(source="PMC"))[0],"NOT_FOUND_MED_PMID")
    def test_europe_multiple(self):
        d=self.ep()
        d["resultList"]["result"]*=2
        self.assertEqual(europe(self.row,d)[0],"HOLD_MULTIPLE_MED_RECORDS")
    def test_europe_id_conflict(self):
        self.assertEqual(europe(self.row,self.ep(doi="10.1234/other"))[0],"HOLD_DOI_MISMATCH")
    def test_ror(self):
        self.assertTrue(explicit({"id":[{"id":"https://ror.org/04q78tk20"}]}))
        self.assertFalse(explicit({"name":"Samsung Medical Center"}))
    def test_missing_affiliation(self):
        self.assertEqual(europe(self.row,self.ep())[0],"MED_MIRROR_ID_TITLE_ONLY")
