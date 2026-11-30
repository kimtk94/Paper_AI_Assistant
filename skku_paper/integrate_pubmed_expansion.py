"""Integrate the immutable 10000-PMID expansion into a staging copy."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile
from pubmed_expand_10000 import inputs, make_plan, CATALOG_SHA
from pubmed_scaleout import checked_zip, file_sha, sha
from pubmed_backfill import audit, summarize, dump
from audit_pubmed_readback import require
from build_unified_staging import counts, snapshot
from integrate_pubmed_backfill import insert

ARTIFACT=15337358300
ARCHIVE_SHA="97ff650738d9732788c5961ede5af31fad764afe33279c5cf1619891c581f12a"
DB_SHA="5ce7ef4b8653ee2230a34472900dca6266192d901b507808320337b255a7030b"
JSONL_SHA="56123b0122ce23fd594b92ac29d879562bbba3e49476eb2a369d1714182e9ada"
BATCH="pubmed_expansion_5000"
EXPECTED={"STAGED_SOURCE_METADATA":4984,"HOLD_AFFILIATION_UNCONFIRMED":10,"HOLD_DOI_MISSING_OR_CONFLICT":6}

def replay(a,tmp):
    rows,excluded,old_dois,fetched=inputs(a.membership,a.staging559,a.baseline,a.catalog)
    plan=make_plan(rows,excluded)
    with checked_zip(a.expansion,ARCHIVE_SHA) as z:
        require(set(z.namelist())=={"checkpoint.sqlite","report.json","publications.jsonl"},"archive layout")
        m=json.loads(z.read("report.json"))
        require(m["status"]=="SCALEOUT_COMPLETE_STAGING" and m["committed"]==5000 and m["cumulative_pubmed_fetched"]==10000 and m["remaining"]==0 and not m["production_promoted"] and not m["external_verification"],"manifest state")
        p=Path(tmp)/"expansion.sqlite";p.write_bytes(z.read("checkpoint.sqlite"))
        raw=z.read("publications.jsonl")
        require(file_sha(p)==DB_SHA==m["checkpoint_sha256"] and sha(raw)==JSONL_SHA==m["jsonl_sha256"],"inner digest")
    with sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
        require([r[0] for r in db.execute("SELECT pmid FROM plan ORDER BY ordinal")]==plan,"plan mismatch")
        scope=json.loads(db.execute("SELECT value FROM metadata WHERE key='scope'").fetchone()[0])
        require(scope==m["scope"] and scope["plan_sha"]==sha(dump(plan).encode()),"scope mismatch")
        require(audit(db,plan,rows)==5000 and db.execute("SELECT count(*) FROM batches").fetchone()[0]==200,"raw coverage")
        records=summarize(db,old_dois)
        require("".join(dump(r)+"\n" for r in records).encode()==raw,"replay mismatch")
    require(dict(Counter(r["backfill_status"] for r in records))==EXPECTED==m["status_counts"],"disposition mismatch")
    require(not fetched.intersection(r["pmid"] for r in records),"prior overlap")
    return rows,records

def run(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            rows,records=replay(a,tmp)
            p=Path(tmp)/"staging.sqlite"
            with checked_zip(a.catalog,CATALOG_SHA) as z:
                b=z.read("staging_5004.sqlite")
                require(sha(b)==json.loads(z.read("report.json"))["sqlite_sha256"],"baseline digest")
                p.write_bytes(b)
            db=sqlite3.connect(p);db.row_factory=sqlite3.Row
            try:
                db.execute("PRAGMA foreign_keys=ON")
                before=counts(db)
                require(before=={"publications":5004,"authorships":114833,"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"baseline counts")
                changed=("publications","authorships","pubmed_source_details","pubmed_author_evidence","quality_control","collection_status","update_log","backfill_hold")
                unchanged=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'") if r[0] not in changed]
                prior={t:snapshot(db,t) for t in unchanged}
                old={t:{r[0]:sha(dump(list(r)[1:]).encode()) for r in db.execute("SELECT rowid,* FROM "+t)} for t in changed}
                eligible=[r for r in records if r["backfill_status"]=="STAGED_SOURCE_METADATA"]
                held=[r for r in records if r["backfill_status"]!="STAGED_SOURCE_METADATA"]
                with db:
                    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(BATCH,"PubMed",ARTIFACT,ARCHIVE_SHA,len(records),"EXPANSION_REPLAY_STAGING"))
                    for r in eligible: insert(db,r,batch_id=BATCH,artifact_id=ARTIFACT)
                    for r in held: db.execute("INSERT INTO backfill_hold VALUES(?,?,?,?,?)",(r["pmid"],r["backfill_status"],BATCH,sha(dump(r).encode()),dump(r)))
                    db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",(BATCH,"EXPANSION_INTEGRATION","5000 replayed; 4984 staged, 16 held"))
                    require(prior=={t:snapshot(db,t) for t in unchanged},"unchanged relations drift")
                    for t,previous in old.items():
                        now={r[0]:sha(dump(list(r)[1:]).encode()) for r in db.execute("SELECT rowid,* FROM "+t) if r[0] in previous}
                        require(now==previous,"prior rows changed: "+t)
                    after=counts(db)
                    require(after=={"publications":9988,"authorships":before["authorships"]+sum(len(r["authors"]) for r in eligible),"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"output counts")
                    require(db.execute("SELECT count(*) FROM backfill_hold").fetchone()[0]==32,"hold count")
                    require(db.execute("SELECT count(*) FROM external_qc_disposition").fetchone()[0]==40,"prior external QC")
                    pmids=[x[0] for x in db.execute("SELECT pmid FROM publications WHERE source='PubMed' UNION ALL SELECT pmid FROM backfill_hold")]
                    require(len(pmids)==len(set(pmids))==10000 and set(pmids)<=set(rows),"membership reconciliation")
                    require(not db.execute("PRAGMA foreign_key_check").fetchall() and db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
                    hold_counts=dict(db.execute("SELECT status,count(*) FROM backfill_hold GROUP BY status"))
            finally:db.close()
            final=out/"staging_9988.sqlite"
            with final.open("xb") as f:f.write(p.read_bytes())
            (out/"expansion_hold.jsonl").write_text("".join(dump(r)+"\n" for r in held),encoding="utf8")
            report.update(status="EXPANSION_INTEGRATED_STAGING",before=before,after=after,replayed=5000,raw_batches_replayed=200,staged_new=4984,held_new=16,held_total=32,hold_counts=hold_counts,pubmed_fetched=10000,prior_rows_preserved=True,sqlite_sha256=file_sha(final))
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="EXPANSION_INTEGRATED_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging559","baseline","catalog","expansion","out"):p.add_argument("--"+n,required=True)
    raise SystemExit(0 if run(p.parse_args()) else 1)
