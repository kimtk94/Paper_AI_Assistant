import unittest
import sqlite3
from pathlib import Path
from integrate_external_qc import classify,schema

def pair(cr,ep):
    return [{"source":"Crossref","status":cr},{"source":"EuropePMC","status":ep}]

class IntegrationTests(unittest.TestCase):
    def test_publisher_pass(self):
        self.assertEqual(classify(pair("PUBLISHER_DOI_TITLE_EXPLICIT_SKKU","MED_MIRROR_ID_TITLE_SKKU"))[0],"PUBLISHER_CROSSCHECK_PASS")
    def test_mirror_only(self):
        self.assertEqual(classify(pair("PUBLISHER_DOI_TITLE_ONLY","MED_MIRROR_ID_TITLE_SKKU"))[0],"AFFILIATION_NOT_INDEPENDENTLY_CONFIRMED")
    def test_conflict_overrides_publisher(self):
        self.assertEqual(classify(pair("PUBLISHER_DOI_TITLE_EXPLICIT_SKKU","HOLD_DOI_MISMATCH")),("HOLD_CONFLICT_OR_ERROR",["EuropePMC:HOLD_DOI_MISMATCH"]))
    def test_source_error(self):
        self.assertEqual(classify(pair("SOURCE_ERROR","MED_MIRROR_ID_TITLE_SKKU"))[0],"HOLD_CONFLICT_OR_ERROR")
    def test_missing_source(self):
        with self.assertRaises(ValueError): classify([{"source":"Crossref","status":"PUBLISHER_DOI_TITLE_ONLY"}])
    def test_duplicate_source(self):
        with self.assertRaises(ValueError): classify([{"source":"Crossref","status":"PUBLISHER_DOI_TITLE_ONLY"}]*2)
    def test_schema_guard(self):
        db=sqlite3.connect(":memory:")
        try:
            db.executescript(Path(__file__).with_name("catalog_schema.sql").read_text())
            schema(db)
            db.execute("PRAGMA foreign_keys=OFF")
            with self.assertRaises(sqlite3.IntegrityError):
                db.execute("INSERT INTO external_qc_disposition VALUES(?,?,?,?,?,?,?)",("p","b","HOLD_CONFLICT_OR_ERROR","x","y","[]",1))
        finally: db.close()
