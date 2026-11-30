import unittest
from pubmed_incremental import validate_chain,plan_next,date_rows,FIXED,plan_for_target,POPULATION

class IncrementalTests(unittest.TestCase):
    def test_fixed(self):
        self.assertEqual(validate_chain([]),FIXED)
    def test_next(self):
        self.assertEqual(validate_chain([{"target":14000,"artifact_id":123,"sha256":"a"*64}])[-1]["target"],14000)
    def test_gap(self):
        with self.assertRaises(ValueError):validate_chain([{"target":15000,"artifact_id":123,"sha256":"a"*64}])
    def test_bad_hash(self):
        with self.assertRaises(ValueError):validate_chain([{"target":14000,"artifact_id":123,"sha256":"bad"}])
    def test_duplicate(self):
        with self.assertRaises(ValueError):validate_chain([{"target":14000,"artifact_id":FIXED[-1]["artifact_id"],"sha256":"a"*64}])
    def test_plan(self):
        rows={str(i):[] for i in range(1,1005)}
        self.assertEqual(len(plan_next(rows,{"1","2","3"},1000)),1000)
        self.assertNotIn("1",plan_next(rows,{"1"},1000))
    def test_final_short(self):
        self.assertEqual(len(plan_next({str(i):[] for i in range(174)},set(),174)),174)
    def test_book_hold(self):
        self.assertEqual(date_rows([{"pmid":"1","record_status":"BOOK_METADATA_HOLD","backfill_status":"HOLD_UNSUPPORTED_RECORD"}])[0]["date_status"],"HOLD_UNSUPPORTED_RECORD")

    def test_final_catalog_only_alias(self):
        rows={str(i):[] for i in range(1,POPULATION+1)}
        fetched={str(i) for i in range(1,POPULATION-173)}
        excluded=fetched|{str(POPULATION),str(POPULATION-1),"99999999"}
        with self.assertRaises(ValueError):plan_next(rows,excluded,174)
        final=plan_for_target(rows,excluded,fetched,POPULATION)
        self.assertEqual(len(final),174)
        self.assertEqual(set(final),set(rows)-fetched)
        self.assertIn(str(POPULATION),final)
    def test_prior_plan_unchanged(self):
        rows={str(i):[] for i in range(1,1100)}
        self.assertEqual(plan_for_target(rows,{"1","2"},{"1"},11),plan_next(rows,{"1","2"},10))
