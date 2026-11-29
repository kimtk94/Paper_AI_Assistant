import unittest
import xml.etree.ElementTree as ET
from pubmed_efetch_pilot import normalize_doi,parse_batch,parse_article,select,load_memberships
from pathlib import Path
from tempfile import TemporaryDirectory

XML=b'''<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>1</PMID><Article><Journal><JournalIssue><PubDate><Year>2023</Year></PubDate></JournalIssue><Title>Journal</Title></Journal><ArticleTitle>Example <i>title</i></ArticleTitle><ELocationID EIdType="doi">10.1234/ABC</ELocationID><ArticleDate DateType="Electronic"><Year>2022</Year></ArticleDate><AuthorList CompleteYN="Y"><Author><LastName>Example</LastName><AffiliationInfo><Affiliation>Samsung Medical Center, Sungkyunkwan University, Korea</Affiliation></AffiliationInfo></Author><Author><LastName>Other</LastName><AffiliationInfo><Affiliation>Samsung Medical Center</Affiliation></AffiliationInfo></Author></AuthorList></Article></MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi">10.1234/abc</ArticleId></ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>'''

class EFetchTests(unittest.TestCase):
    def row(self,raw=XML):
        return parse_batch(raw,["1"],{"1":["2022","2023"]},{"1":"adjacent"})[0]
    def test_doi(self):
        self.assertEqual(normalize_doi("https://doi.org/10.1234/ABC"),"10.1234/abc")
        self.assertIsNone(normalize_doi("invalid"))
    def test_dates(self):
        r=self.row()
        self.assertEqual(r["canonical_year"],"2023")
        self.assertTrue(r["search_years_explicitly_supported"])
        self.assertTrue(r["canonical_year_in_search"])
        self.assertEqual(len(r["publication_dates"]),2)
    def test_affiliation(self):
        r=self.row()
        self.assertTrue(r["authors"][0]["skku_explicit_phrase"])
        self.assertFalse(r["authors"][1]["skku_explicit_phrase"])
        self.assertFalse(r["independently_verified"])
    def test_hospital_only(self):
        self.assertEqual(self.row(XML.replace(b", Sungkyunkwan University",b""))["affiliation_status"],"NOT_VERIFIED")
    def test_conflicting_doi(self):
        r=self.row(XML.replace(b"10.1234/ABC",b"10.1234/other"))
        self.assertIsNone(r["doi"])
        self.assertEqual(r["doi_status"],"HOLD_CONFLICT_OR_INVALID")
    def test_missing_pmid(self):
        with self.assertRaises(ValueError):
            parse_batch(b"<PubmedArticleSet/>",["1"],{"1":["2022"]},{"1":"single"})
    def test_unexpected_pmid(self):
        with self.assertRaises(ValueError):
            self.row(XML.replace(b"<PMID>1",b"<PMID>2"))
    def test_deterministic_selection(self):
        rows={str(i):["2020"] if i<=20 else ["2020","2021"] if i<=30 else ["2020","2022"] for i in range(1,51)}
        self.assertEqual(select(rows),select(dict(reversed(list(rows.items())))))
        self.assertEqual(len(select(rows)),40)
    def test_archive_mismatch(self):
        with TemporaryDirectory() as d:
            p=Path(d)/"bad.zip";p.write_bytes(b"bad")
            with self.assertRaises(ValueError): load_memberships(p)
