import json,sqlite3,unittest
from unified_pubmed_population import schema,add,links
class PopulationTests(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(":memory:")
        self.db.execute("PRAGMA foreign_keys=ON")
        self.db.execute("CREATE TABLE publications(paper_id TEXT PRIMARY KEY,pmid TEXT,doi TEXT,source TEXT)")
        schema(self.db)
        self.db.execute("INSERT INTO population_batches VALUES(1,'digest','test',3)")
    def tearDown(self): self.db.close()
    def raw(self,pmid,doi):
        return json.dumps({"pmid":pmid,"doi":doi,"record_status":"METADATA_ONLY","backfill_status":"STAGED_SOURCE_METADATA","publication_dates":[{"kind":"journal_issue","year":"2024","month":"Jan"}],"authors":[]})
    def test_collision_and_alias(self):
        add(self.db,self.raw("1","10.1234/ABC"),1)
        add(self.db,self.raw("2","10.1234/abc"),1)
        add(self.db,self.raw("3","10.1234/xyz"),1)
        self.db.execute("INSERT INTO publications VALUES('OA','3','10.1234/xyz','OpenAlex')")
        links(self.db)
        self.assertEqual(dict(self.db.execute("SELECT disposition,count(*) FROM population_review GROUP BY disposition")),{"HOLD_DUPLICATE_DOI":2,"HOLD_CATALOG_ALIAS":1})
        self.assertEqual(self.db.execute("SELECT count(*) FROM publications").fetchone()[0],1)
    def test_duplicate_pmid_rejected(self):
        add(self.db,self.raw("1","10.1234/a"),1)
        with self.assertRaises(sqlite3.IntegrityError):add(self.db,self.raw("1","10.1234/b"),1)
    def test_source_hold(self):
        add(self.db,self.raw("1","10.1234/a"),1,"HOLD_AFFILIATION_UNCONFIRMED")
        self.assertEqual(self.db.execute("SELECT disposition FROM population_review").fetchone()[0],"HOLD_SOURCE")
    def test_date_hold(self):
        r=json.loads(self.raw("1","10.1234/a"));r["publication_dates"]=[]
        add(self.db,json.dumps(r),1)
        self.assertEqual(self.db.execute("SELECT disposition FROM population_review").fetchone()[0],"HOLD_DATE")
