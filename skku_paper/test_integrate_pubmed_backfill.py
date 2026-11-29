import unittest
import sqlite3
from pathlib import Path
from integrate_pubmed_backfill import insert,disposition,BATCH
from build_unified_staging import add_schema
from test_unified_staging import sample

class IntegrateTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(":memory:")
        self.db.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
        add_schema(self.db)
        self.db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(BATCH,"PubMed",15324051603,"hash",2,"STAGING"))
        self.db.execute("CREATE TABLE backfill_hold(pmid TEXT PRIMARY KEY,status TEXT,batch_id TEXT,record_sha256 TEXT,raw_json TEXT)")
    def tearDown(self): self.db.close()
    def record(self):
        return dict(sample(),backfill_status="STAGED_SOURCE_METADATA")
    def test_insert(self):
        disposition(self.db,self.record())
        self.assertEqual(self.db.execute("SELECT batch_id,promotion FROM publications").fetchone(),(BATCH,0))
        self.assertEqual(self.db.execute("SELECT count(*) FROM pubmed_author_evidence").fetchone()[0],1)
    def test_hold(self):
        disposition(self.db,dict(self.record(),backfill_status="HOLD_AFFILIATION_UNCONFIRMED"))
        self.assertEqual(self.db.execute("SELECT count(*) FROM publications").fetchone()[0],0)
        self.assertEqual(self.db.execute("SELECT count(*) FROM backfill_hold").fetchone()[0],1)
    def test_no_identity_merge(self):
        insert(self.db,self.record())
        self.assertIsNone(self.db.execute("SELECT author_id FROM authorships").fetchone()[0])
    def test_duplicate(self):
        insert(self.db,self.record())
        with self.assertRaises(sqlite3.IntegrityError): insert(self.db,self.record())
    def test_promotion_guard(self):
        with self.assertRaises(ValueError): insert(self.db,dict(self.record(),production_promoted=True))
    def test_independent_guard(self):
        with self.assertRaises(ValueError): insert(self.db,dict(self.record(),independently_verified=True))
