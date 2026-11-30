import tempfile,unittest,pathlib
from cursor_backfill import connect,commit_page
from openalex_resume_audit import audit,verify_resume
def work(i):
    return {'id':f'https://openalex.org/W{i}','doi':f'https://doi.org/10.1234/test{i}','title':f'Work {i}','publication_date':'2020-01-01','authorships':[{'institutions':[{'id':'https://openalex.org/I848706'}],'author':{'id':'https://openalex.org/A1'}}]}
def page(ids,nxt):
    return {'meta':{'count':3,'next_cursor':nxt},'results':[work(i) for i in ids]}
class ResumeAuditTests(unittest.TestCase):
    def test_three_pages(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=pathlib.Path(tmp)/'stage.sqlite'
            db,cfg=connect(p,'2020-01-01','2020-12-31',1)
            commit_page(db,cfg,'*',page([1],'c2'));db.close()
            a=audit(p)
            db,cfg=connect(p,'2020-01-01','2020-12-31',1)
            commit_page(db,cfg,'c2',page([2],'c3'));db.close()
            b=audit(p);verify_resume(a,b)
            db,cfg=connect(p,'2020-01-01','2020-12-31',1)
            commit_page(db,cfg,'c3',page([3],None));db.close()
            c=audit(p);verify_resume(b,c)
            self.assertEqual((c['pages'],c['works'],c['done']),(3,3,True))
    def test_hash_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=pathlib.Path(tmp)/'stage.sqlite';db,cfg=connect(p,'2020-01-01','2020-12-31',1)
            commit_page(db,cfg,'*',page([1],'c2'))
            with db:db.execute("UPDATE pages SET sha256='bad'")
            db.close()
            with self.assertRaisesRegex(ValueError,'page digest'):audit(p)
    def test_resume_prefix(self):
        before=dict(config={},pages=1,works=1,done=False,population_at_start=3,page_hashes=['a'])
        with self.assertRaisesRegex(ValueError,'prior page modified'):verify_resume(before,{**before,'page_hashes':['b']})
