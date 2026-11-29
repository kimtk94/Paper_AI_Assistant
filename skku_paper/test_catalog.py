import sqlite3
import unittest
from pathlib import Path
from build_catalog import put_work,put_qc,SKKU

class CatalogTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(":memory:")
        self.db.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
        self.db.execute("INSERT INTO collection_status VALUES('b','test',1,'sha',1,'STAGING')")
    def tearDown(self): self.db.close()
    def work(self,pid="W1",doi="10.1234/abc",author="A1",name="Same Name"):
        return dict(paper_id=pid,doi=doi,review_status="METADATA_ONLY",affiliation_status="OPENALEX_DIRECT_MATCH",source="OpenAlex",authors=[{"author":{"id":author,"display_name":name},"institutions":[{"id":SKKU}]}])
    def test_same_name_separate_ids(self):
        put_work(self.db,self.work(),"b")
        put_work(self.db,self.work("W2","10.1234/def","A2"),"b")
        self.assertEqual(self.db.execute("SELECT count(*) FROM researchers").fetchone()[0],2)
    def test_duplicate_doi(self):
        put_work(self.db,self.work(),"b")
        with self.assertRaises(sqlite3.IntegrityError): put_work(self.db,self.work("W2"),"b")
    def test_false_affiliation(self):
        x=self.work();x["authors"][0]["institutions"]=[]
        with self.assertRaises(ValueError): put_work(self.db,x,"b")
    def test_score_without_fulltext(self):
        put_work(self.db,self.work(),"b")
        with self.assertRaises(sqlite3.IntegrityError):
            self.db.execute("INSERT INTO paper_evaluation(paper_id,novelty,evidence_json,review_status) VALUES('W1',15,'{}','FULLTEXT_REVIEWED')")
    def test_wrong_qc_doi(self):
        put_work(self.db,self.work(),"b")
        with self.assertRaises(ValueError):
            put_qc(self.db,{"paper_id":"W1","doi":"10.1234/wrong","status":"TEST"},"b","Crossref")
    def test_no_promotion(self):
        put_work(self.db,self.work(),"b")
        self.assertEqual(self.db.execute("SELECT promoted FROM dashboard").fetchone()[0],0)
    def test_missing_paper_foreign_key(self):
        with self.assertRaises(sqlite3.IntegrityError):
            self.db.execute("INSERT INTO research_gap VALUES('G','missing','claim','url','NOT_VERIFIED')")
