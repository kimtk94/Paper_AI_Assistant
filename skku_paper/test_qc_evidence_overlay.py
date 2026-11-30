import sqlite3,unittest
from qc_evidence_overlay import schema
class OverlayTests(unittest.TestCase):
    def test_original_hold_not_promoted(self):
        with sqlite3.connect(":memory:") as db:
            db.execute("PRAGMA foreign_keys=ON")
            db.execute("CREATE TABLE pubmed_population_records(pmid TEXT PRIMARY KEY,doi TEXT,title TEXT,disposition TEXT)")
            db.execute("CREATE VIEW population_review AS SELECT * FROM pubmed_population_records")
            db.executemany("INSERT INTO pubmed_population_records VALUES(?,?,?,?)",[("1","doi","title","HOLD_SOURCE"),("2","doi2","title2","HOLD_DATE")])
            schema(db)
            db.execute("INSERT INTO external_hold_evidence VALUES('1',1,'a','b','c','match',1,'AFFILIATION_RECOVERY_CANDIDATE','{}',x'00',0)")
            self.assertEqual(dict(db.execute("SELECT pmid,overlay_status FROM hold_review_overlay")),{"1":"RECOVERY_CANDIDATE_NOT_APPLIED","2":"NOT_CHECKED"})
            self.assertEqual(db.execute("SELECT disposition FROM pubmed_population_records WHERE pmid='1'").fetchone()[0],"HOLD_SOURCE")
            with self.assertRaises(sqlite3.IntegrityError):db.execute("UPDATE external_hold_evidence SET applied=1")
