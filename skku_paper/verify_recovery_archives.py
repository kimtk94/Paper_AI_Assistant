"""Read-only verification of pinned SKKU recovery archives."""
import hashlib
import json
import sqlite3
import sys
import tempfile
import zipfile
from pathlib import Path

SPECS = {
    "15324472840": ("1748a8074f0342183947249eb220cffeda51aa496d0c6a4fbb19978d5909f8d0", "checkpoint.sqlite", "checkpoint_sha256", {"records": 4460, "batches": 179, "errors": 0}),
    "15324044743": ("c6812392c84cad0708a108a57be3657d98b9268db33ad4f4f405122e2164349b", "staging_5004.sqlite", "sqlite_sha256", {"publications": 5004, "pubmed_source_details": 4984, "researchers": 267, "backfill_hold": 16}),
    "15336101111": ("957a204ef065c0462908d8ce00425a845d268bda92d1c62251dae82cda9d0d19", "staging_date_qc.sqlite", "sqlite_sha256", {"publications": 5004, "publication_date_qc": 4984, "researchers": 267, "backfill_hold": 16}),
}

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def require(condition, message):
    if not condition:
        raise ValueError(message)

def verify(directory):
    results = []
    for artifact, (sha, member, key, counts) in SPECS.items():
        archive = directory / (artifact + ".zip")
        require(digest(archive) == sha, f"{artifact}: archive SHA mismatch")
        with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory() as tmp:
            require(z.testzip() is None, f"{artifact}: CRC failure")
            report = json.loads(z.read("report.json"))
            require(report["production_promoted"] is False, "Unexpected production state")
            path = Path(tmp) / "restored.sqlite"
            path.write_bytes(z.read(member))
            require(digest(path) == report[key], f"{artifact}: inner SHA mismatch")
            with sqlite3.connect(path.as_uri() + "?mode=ro", uri=True) as db:
                require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "SQLite corruption")
                require(not db.execute("PRAGMA foreign_key_check").fetchall(), "Foreign key failure")
                actual = {t: db.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0] for t in counts}
                require(actual == counts, f"{artifact}: row count mismatch")
            if "jsonl_sha256" in report:
                require(hashlib.sha256(z.read("publications.jsonl")).hexdigest() == report["jsonl_sha256"], "JSONL SHA mismatch")
        results.append({"artifact": artifact, "sha256": sha, "counts": actual, "status": "PASS"})
    return results

if __name__ == "__main__":
    print(json.dumps({"verified": verify(Path(sys.argv[1])), "drive_verified": False, "production_promoted": False}, indent=2))
