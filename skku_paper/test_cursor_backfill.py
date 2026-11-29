import sqlite3
import tempfile
import unittest
from pathlib import Path
from cursor_backfill import connect,commit_page,summary,ID

def work(n,doi=None):
    return {"id":f"https://openalex.org/W{n}","doi":doi or f"10.1234/{n}","title":f"work {n}","publication_date":"2020-01-01","authorships":[{"institutions":[{"id":ID}]}]}
def page(rows,cursor="next",count=3):
    return {"meta":{"count":count,"next_cursor":cursor},"results":rows}

class CursorTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.path=Path(self.tmp.name)/"db.sqlite"
        self.db,self.cfg=connect(self.path,"2020-01-01","2020-12-31",2)
    def tearDown(self):
        self.db.close()
        self.tmp.cleanup()
    def test_resume(self):
        commit_page(self.db,self.cfg,"*",page([work(1),work(2)]))
        self.db.close()
        self.db,self.cfg=connect(self.path,"2020-01-01","2020-12-31",2)
        commit_page(self.db,self.cfg,"next",page([work(3)],None))
        s=summary(self.db)
        self.assertEqual((s["pages"],s["unique_works"],s["cursor_exhausted"]),(2,3,True))
    def test_doi_collision_rolls_back_entire_page(self):
        commit_page(self.db,self.cfg,"*",page([work(1)]))
        with self.assertRaises(sqlite3.IntegrityError):
            commit_page(self.db,self.cfg,"next",page([work(2),work(3,"10.1234/1")],"later"))
        self.assertEqual(self.db.execute("SELECT cursor,pages FROM state").fetchone(),("next",1))
        self.assertEqual(summary(self.db)["unique_works"],1)
    def test_population_drift(self):
        commit_page(self.db,self.cfg,"*",page([work(1)]))
        with self.assertRaises(ValueError): commit_page(self.db,self.cfg,"next",page([work(2)],"later",4))
        self.assertEqual(summary(self.db)["pages"],1)
    def test_scope_mismatch(self):
        with self.assertRaises(ValueError): connect(self.path,"2020-01-01","2021-12-31",2)
    def test_stale_cursor(self):
        commit_page(self.db,self.cfg,"*",page([work(1)]))
        with self.assertRaises(ValueError): commit_page(self.db,self.cfg,"*",page([work(2)],"later"))
    def test_terminal_count_mismatch(self):
        with self.assertRaises(ValueError): commit_page(self.db,self.cfg,"*",page([work(1)],None))
        self.assertEqual(summary(self.db)["pages"],0)
    def test_non_skku(self):
        bad=work(1);bad["authorships"]=[]
        with self.assertRaises(ValueError): commit_page(self.db,self.cfg,"*",page([bad]))
        self.assertEqual(summary(self.db)["pages"],0)
