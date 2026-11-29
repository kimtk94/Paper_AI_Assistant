import unittest
from fallback_qc import examine

ROW={"doi":"10.1234/test","title":"Example paper"}
def epmc(doi="10.1234/test",title="Example paper",aff="Sungkyunkwan University"):
    return {"resultList":{"result":[{"doi":doi,"title":title,"authorList":{"author":[{"fullName":"A B","authorAffiliationDetailsList":{"authorAffiliation":[{"affiliation":aff}]}}]}}]}}
class FallbackTests(unittest.TestCase):
    def test_epmc_exact(self):
        self.assertEqual(examine("EuropePMC",ROW,epmc())[0],"DOI_TITLE_EXPLICIT_AFFILIATION_MATCH")
    def test_hospital_only(self):
        self.assertEqual(examine("EuropePMC",ROW,epmc(aff="Samsung Medical Center"))[0],"DOI_TITLE_MATCH_AFFILIATION_NOT_VERIFIED")
    def test_wrong_title(self):
        self.assertEqual(examine("EuropePMC",ROW,epmc(title="Unrelated"))[0],"DOI_MATCH_TITLE_NOT_VERIFIED")
    def test_wrong_doi(self):
        self.assertEqual(examine("EuropePMC",ROW,epmc(doi="10.1234/other"))[0],"NOT_FOUND_OR_DOI_MISMATCH")
    def test_not_found(self):
        self.assertEqual(examine("DataCite",ROW,None)[0],"NOT_FOUND_OR_DOI_MISMATCH")
    def test_datacite_ror(self):
        raw={"data":{"attributes":{"doi":ROW["doi"],"titles":[{"title":ROW["title"]}],"creators":[{"name":"A B","affiliation":[{"name":"SKKU","affiliationIdentifier":"https://ror.org/04q78tk20"}]}]}}}
        self.assertEqual(examine("DataCite",ROW,raw)[0],"DOI_TITLE_EXPLICIT_AFFILIATION_MATCH")
