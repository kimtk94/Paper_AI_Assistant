import sqlite3
import unittest
from unittest.mock import patch
from pubmed_backfill import initialize,audit,save_batch,plan_ids,dump,summarize

class BackfillTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(":memory:")
        self.plan=["1","2"]
        self.rows={"1":["2020"],"2":["2021"]}
        initialize(self.db,self.plan,{"scope":"test"})
    def tearDown(self): self.db.close()
    def parsed(self,raw,ids,rows):
        return [{"pmid":p,"record_status":"METADATA_ONLY","doi_status":"VALID_SINGLE","doi":"10.1234/"+p,"affiliation_status":"EXPLICIT_SKKU_PHRASE"} for p in ids]
    def test_deterministic_plan(self):
        self.assertEqual(plan_ids(self.rows,{"1"},2),["2"])
    def test_scope_mismatch(self):
        with self.assertRaises(ValueError): initialize(self.db,self.plan,{"scope":"other"})
    def test_plan_mismatch(self):
        with self.assertRaises(ValueError): initialize(self.db,["2","1"],{"scope":"test"})
    @patch("pubmed_backfill.parse_records")
    def test_resume_and_replay(self,m):
        m.side_effect=self.parsed
        self.assertEqual(audit(self.db,self.plan,self.rows),0)
        save_batch(self.db,0,self.plan,b"xml",self.rows)
        initialize(self.db,self.plan,{"scope":"test"})
        self.assertEqual(audit(self.db,self.plan,self.rows),2)
    @patch("pubmed_backfill.parse_records")
    def test_corrupted_raw(self,m):
        m.side_effect=self.parsed
        save_batch(self.db,0,self.plan,b"xml",self.rows)
        self.db.execute("UPDATE batches SET raw=?",(b"bad",))
        with self.assertRaises(ValueError): audit(self.db,self.plan,self.rows)
    @patch("pubmed_backfill.parse_records")
    def test_corrupted_payload(self,m):
        m.side_effect=self.parsed
        save_batch(self.db,0,self.plan,b"xml",self.rows)
        self.db.execute("UPDATE records SET payload='{}' WHERE pmid='1'")
        with self.assertRaises(ValueError): audit(self.db,self.plan,self.rows)
    @patch("pubmed_backfill.parse_records")
    def test_rollback(self,m):
        m.return_value=[{"pmid":"1"},{"pmid":"1"}]
        with self.assertRaises(sqlite3.IntegrityError): save_batch(self.db,0,self.plan,b"xml",self.rows)
        self.assertEqual(self.db.execute("SELECT count(*) FROM batches").fetchone()[0],0)
    @patch("pubmed_backfill.parse_records")
    def test_existing_doi_hold(self,m):
        m.side_effect=self.parsed
        save_batch(self.db,0,self.plan,b"xml",self.rows)
        r=summarize(self.db,{"10.1234/1"})
        self.assertEqual([x["backfill_status"] for x in r],["HOLD_EXISTING_CATALOG_DOI","STAGED_SOURCE_METADATA"])
    @patch("pubmed_backfill.parse_records")
    def test_duplicate_doi_hold(self,m):
        m.return_value=[dict(r,doi="10.1234/same") for r in self.parsed(None,self.plan,None)]
        save_batch(self.db,0,self.plan,b"xml",self.rows)
        self.assertEqual([r["backfill_status"] for r in summarize(self.db,set())],["HOLD_BATCH_DOI_DUPLICATE"]*2)
