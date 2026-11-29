import sqlite3
import unittest
from pathlib import Path
from build_unified_staging import add_schema,insert_record,counts,snapshot

def sample():
    return {"record_status":"METADATA_ONLY","independently_verified":False,"production_promoted":False,"pmid":"123","doi":"10.1234/test","doi_status":"VALID_SINGLE","identifiers":[],"title":"Test","journal":"Journal","publication_types":["Journal Article"],"abstract_sections":[{"label":None,"text":"Example"}],"affiliation_status":"EXPLICIT_SKKU_PHRASE","canonical_year":"2023","canonical_year_basis":"journal_issue_explicit_year","publication_dates":[],"search_years":["2023"],"authors":[{"position":1,"collective_name":None,"fore_name":"A","last_name":"Kim","affiliations":["Sungkyunkwan University"],"identifiers":[],"skku_explicit_phrase":True}]}

class UnifiedTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(":memory:")
        self.db.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
        add_schema(self.db)
        self.db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",("pubmed_pilot","PubMed",15323316934,"hash",1,"STAGING"))
    def tearDown(self): self.db.close()
    def test_preserve_raw(self):
        insert_record(self.db,sample())
        self.assertEqual(counts(self.db)["publications"],1)
        self.assertEqual(self.db.execute("SELECT publication_date,promotion FROM publications").fetchone(),(None,0))
        self.assertEqual(self.db.execute("SELECT canonical_year FROM pubmed_source_details").fetchone()[0],"2023")
    def test_no_author_identity_inference(self):
        insert_record(self.db,sample())
        self.assertEqual(counts(self.db)["researcher_source_ids"],0)
        self.assertIsNone(self.db.execute("SELECT author_id FROM authorships").fetchone()[0])
    def test_duplicate_rejected(self):
        insert_record(self.db,sample())
        with self.assertRaises(sqlite3.IntegrityError): insert_record(self.db,sample())
    def test_promotion_rejected(self):
        r=sample();r["production_promoted"]=True
        with self.assertRaises(ValueError): insert_record(self.db,r)
    def test_unresolved_doi_rejected(self):
        r=sample();r["doi_status"]="HOLD_CONFLICT_OR_INVALID"
        with self.assertRaises(ValueError): insert_record(self.db,r)
    def test_foreign_keys(self):
        insert_record(self.db,sample())
        self.assertEqual(self.db.execute("PRAGMA foreign_key_check").fetchall(),[])
    def test_snapshot_preserved(self):
        before=snapshot(self.db,"researchers")
        insert_record(self.db,sample())
        self.assertEqual(before,snapshot(self.db,"researchers"))
