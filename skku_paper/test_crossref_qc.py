import unittest
from crossref_qc import verify

class CrossrefTests(unittest.TestCase):
    row = {"paper_id": "W1", "doi": "10.1234/test"}
    def message(self, name, doi="10.1234/test"):
        return {"DOI": doi, "author": [{"affiliation": [{"name": name}]}]}
    def test_direct(self):
        self.assertEqual(verify(self.row,self.message("School of Medicine, Sungkyunkwan University"))["status"],"CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH")
    def test_hospital_only(self):
        self.assertEqual(verify(self.row,self.message("Samsung Medical Center"))["status"],"CROSSREF_DOI_MATCH_AFFILIATION_NOT_VERIFIED")
    def test_missing(self):
        self.assertEqual(verify(self.row,{"DOI":"10.1234/test"})["status"],"CROSSREF_DOI_MATCH_AFFILIATION_NOT_VERIFIED")
    def test_doi_mismatch(self):
        self.assertEqual(verify(self.row,self.message("Sungkyunkwan University","10.1234/other"))["status"],"DOI_MISMATCH")
    def test_ror(self):
        msg={"DOI":"10.1234/test","author":[{"affiliation":[{"name":"","id":[{"id":"https://ror.org/04q78tk20"}]}]}]}
        self.assertEqual(verify(self.row,msg)["status"],"CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH")
    def test_ambiguous_saihst(self):
        self.assertEqual(verify(self.row,self.message("SAIHST"))["status"],"CROSSREF_DOI_MATCH_AFFILIATION_NOT_VERIFIED")

if __name__ == "__main__":
    unittest.main()
