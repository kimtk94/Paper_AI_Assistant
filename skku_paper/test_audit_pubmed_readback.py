import unittest
from audit_pubmed_readback import compare,norm_doi,norm_pmid,title_key,require,value
from xml.dom import minidom

class ReadbackTests(unittest.TestCase):
    def row(self,**kw):
        return dict({"pmid":"1","doi":"10.1234/a","title":"A title"},**kw)
    def old(self,**kw):
        return dict({"paper_id":"W1","pmid":"https://pubmed.ncbi.nlm.nih.gov/1/","doi":"https://doi.org/10.1234/A","title":"A title"},**kw)
    def test_exact(self):
        self.assertEqual(compare([self.row()],[self.old()])[0]["status"],"EXACT_ID_AND_TITLE_MATCH")
    def test_no_title_only(self):
        self.assertEqual(compare([self.row()],[self.old(doi=None,pmid=None)])[0]["status"],"NO_IDENTIFIER_MATCH_IN_20")
    def test_conflicting_pmid(self):
        self.assertEqual(compare([self.row()],[self.old(pmid="2")])[0]["status"],"HOLD_IDENTIFIER_OR_TITLE_CONFLICT")
    def test_conflicting_title(self):
        self.assertEqual(compare([self.row()],[self.old(title="Other")])[0]["status"],"HOLD_IDENTIFIER_OR_TITLE_CONFLICT")
    def test_multiple(self):
        self.assertEqual(compare([self.row()],[self.old(pmid=None),self.old(paper_id="W2",doi=None)])[0]["status"],"HOLD_MULTIPLE_CATALOG_MATCHES")
    def test_normalization(self):
        self.assertEqual(norm_pmid("PMID: 123"),"123")
        self.assertIsNone(norm_pmid("abc123"))
        self.assertEqual(norm_doi("HTTPS://DOI.ORG/10.1234/A"),"10.1234/a")
        self.assertIsNone(norm_doi("garbage"))
    def test_dom_text(self):
        self.assertEqual(value(minidom.parseString("<a>Alpha <i>beta</i> gamma</a>").documentElement),"Alpha beta gamma")
    def test_fail_closed(self):
        with self.assertRaises(ValueError): require(False,"bad")
