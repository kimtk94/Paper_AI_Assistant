import hashlib,json,sqlite3,tempfile,unittest
from pathlib import Path
from sheet_export import export
from audit_sheet_export import audit

class AuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.db=self.root/"catalog.sqlite"
        self.out=self.root/"export"
        with sqlite3.connect(self.db) as c:
            c.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
            c.execute("INSERT INTO researchers(author_id,display_name) VALUES ('A1','Same'),('A2','Same')")
        export(self.db,self.out)
    def rewrite(self,tab,change,rehash=True):
        p=self.out/(tab+".json")
        data=json.loads(p.read_bytes())
        change(data)
        p.write_text(json.dumps(data),encoding="utf8")
        if rehash:
            mp=self.out/"manifest.json"
            m=json.loads(mp.read_bytes())
            m[tab]={"rows":data["count"],"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
            mp.write_text(json.dumps(m),encoding="utf8")
    def test_valid(self):
        result=audit(self.db,self.out)
        self.assertEqual(result["rows"]["Researchers"],2)
        self.assertFalse(result["live_sheet_verified"])
    def test_hash_mismatch(self):
        self.rewrite("Researchers",lambda d:d["rows"][0].__setitem__(1,"Changed"),False)
        with self.assertRaisesRegex(ValueError,"manifest digest"): audit(self.db,self.out)
    def test_rehashed_corruption(self):
        self.rewrite("Researchers",lambda d:d["rows"][0].__setitem__(2,"invented"))
        with self.assertRaisesRegex(ValueError,"researcher values"): audit(self.db,self.out)
    def test_rehashed_duplicate(self):
        self.rewrite("Researchers",lambda d:d["rows"].__setitem__(1,d["rows"][0]))
        with self.assertRaisesRegex(ValueError,"researcher values"): audit(self.db,self.out)
    def test_extra_file(self):
        (self.out/"unexpected.txt").touch()
        with self.assertRaisesRegex(ValueError,"unexpected export files"): audit(self.db,self.out)
