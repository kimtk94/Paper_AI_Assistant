import json,sqlite3,tempfile,unittest
from pathlib import Path
from sheet_export import export
class ExportTests(unittest.TestCase):
    def test_empty_and_deterministic(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); db=p/"x.sqlite"
            with sqlite3.connect(db) as c:
                c.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
            a=export(db,p/"a"); b=export(db,p/"b")
            self.assertEqual(a,b)
            self.assertEqual((p/"a/manifest.json").read_bytes(),(p/"b/manifest.json").read_bytes())
            self.assertEqual(a["Researchers"]["count"],0)
            with self.assertRaises(FileExistsError): export(db,p/"a")
    def test_source_ids_and_unknown(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); db=p/"x.sqlite"
            with sqlite3.connect(db) as c:
                c.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
                c.execute("INSERT INTO researchers(author_id,display_name) VALUES ('A2','Same'),('A1','Same')")
            a=export(db,p/"out")
            self.assertEqual([r[0] for r in a["Researchers"]["rows"]],["A1","A2"])
            self.assertIsNone(a["Researchers"]["rows"][0][2])
            self.assertEqual(a["Researchers"]["rows"][0][-1],0)
