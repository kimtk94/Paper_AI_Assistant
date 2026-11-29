import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import zipfile
from pubmed_scaleout import restore,sha,make_plan

class ScaleoutTests(unittest.TestCase):
    def fixture(self,root,scope):
        z=root/"checkpoint.zip";data=b"checkpoint";payload=b"{}\n"
        with zipfile.ZipFile(z,"w") as f:
            f.writestr("checkpoint.sqlite",data)
            f.writestr("publications.jsonl",payload)
            f.writestr("report.json",json.dumps({"status":"CHECKPOINT_PARTIAL","scope":scope,"production_promoted":False,"checkpoint_sha256":sha(data),"jsonl_sha256":sha(payload),"committed":1}))
        return z,sha(z.read_bytes())
    def test_restore(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);z,h=self.fixture(p,{"a":1})
            self.assertEqual(restore(z,h,p,{"a":1})["committed"],1)
            self.assertEqual((p/"checkpoint.sqlite").read_bytes(),b"checkpoint")
    def test_wrong_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);z,h=self.fixture(p,{})
            with self.assertRaises(ValueError):restore(z,"bad",p,{})
    def test_wrong_scope(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);z,h=self.fixture(p,{"a":1})
            with self.assertRaises(ValueError):restore(z,h,p,{"a":2})
    def test_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);z,h=self.fixture(p,{})
            (p/"checkpoint.sqlite").write_bytes(b"original")
            with self.assertRaises(ValueError):restore(z,h,p,{})
            self.assertEqual((p/"checkpoint.sqlite").read_bytes(),b"original")
    @patch("pubmed_scaleout.LIMIT",2)
    def test_plan_exclusion(self):
        rows={"1":[],"2":[],"3":[]}
        self.assertEqual(set(make_plan(rows,{"1"})),{"2","3"})
    @patch("pubmed_scaleout.LIMIT",4)
    def test_plan_insufficient(self):
        with self.assertRaises(ValueError):make_plan({"1":[]},set())
