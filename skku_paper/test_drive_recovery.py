import hashlib
import io
import tempfile
import unittest
import zipfile
from pathlib import Path
from drive_recovery import fetch_verified, validate_map, EXPECTED

def fixture():
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as z:
        z.writestr("payload.txt", "fixture")
    return out.getvalue()

class DriveRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.raw = fixture()
        self.expected = {"one.zip": hashlib.sha256(self.raw).hexdigest()}
        self.mapping = {"one.zip": "mockfile_12345"}

    def test_verified_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "verified"
            fetch_verified(dest, self.mapping, lambda i,p: p.write_bytes(self.raw), self.expected)
            self.assertEqual((dest/"one.zip").read_bytes(), self.raw)

    def test_hash_failure_leaves_no_destination(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "verified"
            with self.assertRaises(ValueError):
                fetch_verified(dest, self.mapping, lambda i,p: p.write_bytes(b"corrupt"), self.expected)
            self.assertFalse(dest.exists())

    def test_existing_destination_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "verified"
            dest.mkdir()
            (dest/"keep").write_text("original")
            with self.assertRaises(ValueError):
                fetch_verified(dest, self.mapping, lambda i,p: p.write_bytes(self.raw), self.expected)
            self.assertEqual((dest/"keep").read_text(), "original")

    def test_missing_and_invalid_id(self):
        for mapping in ({}, {"one.zip":"https://example.com"}):
            with self.assertRaises(ValueError):
                validate_map(mapping, self.expected)

    def test_duplicate_ids(self):
        with self.assertRaises(ValueError):
            validate_map({"one.zip":"mockfile_12345","two.zip":"mockfile_12345"}, {"one.zip":"a","two.zip":"b"})

    def test_expected_six_files(self):
        self.assertEqual(len(EXPECTED), 6)
