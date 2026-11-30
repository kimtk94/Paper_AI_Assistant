"""Reconcile all fetched PubMed source XML against pinned membership."""
import csv
import hashlib
import io
import json
import sqlite3
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SOURCES = {
    "15323425452": ("skku-pmid-membership-15323425452.zip", "1065b382eb2cead2e862622afdb5f36fa71b10a784527bede806630bd45a9b57"),
    "15323316934": ("skku-pubmed-pilot-15323316934.zip", "5fffdcafc2b556c3da8815efa5253ce05a9d8132cadde90275fb897e8011ee04"),
    "15324051603": ("skku-pubmed-backfill-15324051603.zip", "cd82f975ac52d93a12aff18eaf6a9eec238023d27dbd1a9056747c0d7b4b4eab"),
    "15324472840": ("skku-pubmed-scaleout-final-5000-15324472840.zip", "1748a8074f0342183947249eb220cffeda51aa496d0c6a4fbb19978d5909f8d0"),
    "15322354758": ("skku-pubmed-population-15322354758.zip", "1eed5ac5e547065f89dec169b841aa787db38f8d608c5a41897b00993765f768"),
    "15323758009": ("skku-staging-559-15323758009.zip", "30cdccf8307ac37123382779e3bbe2d9d0d191bb9330f18bf1f548db5cf3d429"),
}
CORE_SHA = "43b5e9d4a7a37b5ad40f6f3f5d19f4c33f5b77915d8ebacca22afca95a053bc8"

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def check(ok, message):
    if not ok:
        raise ValueError(message)

def open_sources(directory, drive):
    core = None
    if drive:
        raw = (directory / "SKKU_core_recovery_20261130.zip").read_bytes()
        check(sha(raw) == CORE_SHA, "core SHA mismatch")
        core = zipfile.ZipFile(io.BytesIO(raw))
        check(core.testzip() is None, "core CRC failure")
    result = {}
    try:
        for artifact, (name, expected) in SOURCES.items():
            raw = core.read(name) if drive and artifact == "15324472840" else (directory / (name if drive else artifact + ".zip")).read_bytes()
            check(sha(raw) == expected, artifact + " SHA mismatch")
            z = zipfile.ZipFile(io.BytesIO(raw))
            check(z.testzip() is None, artifact + " CRC failure")
            result[artifact] = z
    finally:
        if core:
            core.close()
    return result

def xml_ids(raw):
    rows = [a.findtext("MedlineCitation/PMID") for a in ET.fromstring(raw).findall("PubmedArticle")]
    check(None not in rows and len(rows) == len(set(rows)), "missing/duplicate XML PMID")
    return set(rows)

def jsonl_ids(z):
    rows = [str(json.loads(line)["pmid"]) for line in z.read("publications.jsonl").splitlines()]
    check(len(rows) == len(set(rows)), "duplicate JSONL PMID")
    return set(rows)

def verify(directory, drive=False):
    archives = open_sources(directory, drive)
    try:
        membership = archives["15323425452"]
        report = json.loads(membership.read("report.json"))
        tsv = membership.read("pmid_memberships.tsv")
        check(sha(tsv) == report["memberships_sha256"], "membership digest mismatch")
        members = [r["pmid"] for r in csv.DictReader(io.StringIO(tsv.decode()), delimiter="\t")]
        check(len(members) == len(set(members)) == 26174, "membership size mismatch")
        population = json.loads(archives["15322354758"].read("report.json"))
        check(population["whole_range_count"] == len(members), "population mismatch")
        pilot = archives["15323316934"]
        pilot_ids = set()
        batches = json.loads(pilot.read("report.json"))["raw_batches"]
        check(len(batches) == 4, "pilot batch count")
        for b in batches:
            raw = pilot.read(b["name"])
            ids = xml_ids(raw)
            check(sha(raw) == b["sha256"] and ids == set(b["requested_pmids"]) and not pilot_ids & ids, "pilot XML mismatch")
            pilot_ids |= ids
        check(pilot_ids == jsonl_ids(pilot) and len(pilot_ids) == 40, "pilot JSONL mismatch")
        seen = pilot_ids.copy()
        for aid, expected, batch_count in [("15324051603", 500, 20), ("15324472840", 4460, 179)]:
            z = archives[aid]
            with tempfile.TemporaryDirectory() as tmp:
                f = Path(tmp) / "checkpoint.sqlite"
                f.write_bytes(z.read("checkpoint.sqlite"))
                with sqlite3.connect(f.as_uri() + "?mode=ro", uri=True) as db:
                    check(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "SQLite integrity")
                    check(not db.execute("PRAGMA foreign_key_check").fetchall(), "SQLite FK")
                    rows = db.execute("SELECT raw,raw_sha256,request_json FROM batches").fetchall()
                    check(len(rows) == batch_count, "checkpoint batch count")
                    fetched = set()
                    for raw, h, req in rows:
                        ids = xml_ids(raw)
                        check(sha(raw) == h and ids == set(json.loads(req)) and not fetched & ids, "checkpoint XML mismatch")
                        fetched |= ids
                    check(fetched == {r[0] for r in db.execute("SELECT pmid FROM records")} == jsonl_ids(z), "checkpoint JSONL mismatch")
                    check(len(fetched) == expected and not seen & fetched, "cross-tranche duplicate")
                    seen |= fetched
        check(len(seen) == 5000 and seen <= set(members), "source population mismatch")
        return {"source": "drive_backup_files" if drive else "github_artifacts", "unique_fetched": len(seen), "xml_batches": 203, "population": len(members), "unfetched": len(set(members)-seen), "external_verification": False, "production_promoted": False}
    finally:
        for z in archives.values():
            z.close()

if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1]), "--drive" in sys.argv[2:]), indent=2))
