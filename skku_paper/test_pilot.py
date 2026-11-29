import unittest
from pilot import doi_norm, direct, normalize, ID
class Tests(unittest.TestCase):
    def test_doi(self):
        self.assertEqual(doi_norm("HTTPS://doi.org/10.1234/ABC"),"10.1234/abc")
        self.assertIsNone(doi_norm("bad"))
    def test_hospital_only(self):
        self.assertFalse(direct({"institutions":[{"id":"https://openalex.org/I1","lineage":[ID]}]}))
    def test_direct(self):
        self.assertTrue(direct({"institutions":[{"id":ID}]}))
    def test_unknown(self):
        r=normalize({"id":"W1","authorships":[]})
        self.assertEqual(r["affiliation_status"],"NOT_VERIFIED")
        self.assertIsNone(r["doi"])
if __name__=="__main__": unittest.main()

