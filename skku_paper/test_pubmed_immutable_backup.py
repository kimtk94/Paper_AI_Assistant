import hashlib,tempfile,unittest,zipfile
from pathlib import Path
from pubmed_immutable_backup import entries,verify
class BackupTests(unittest.TestCase):
    def test_manifest(self):
        self.assertEqual(len(entries()),24)
    def test_archive_hash(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"x.zip"
            with zipfile.ZipFile(path,"w") as z:z.writestr("x","ok")
            self.assertGreater(verify(path,{"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}),0)
            with self.assertRaises(ValueError):verify(path,{"sha256":"0"*64})
