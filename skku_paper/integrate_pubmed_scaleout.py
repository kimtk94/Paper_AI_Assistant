"""Integrate final scaleout checkpoint into a preserved staging copy."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile
from pubmed_scaleout import inputs,make_plan,checked_zip,STAGING_SHA,SQLITE_SHA,sha,file_sha
from pubmed_backfill import audit,summarize,dump
from audit_pubmed_readback import require
from build_unified_staging import snapshot,counts
from integrate_pubmed_backfill import insert

ARTIFACT=15324472840
ARCHIVE_SHA="1748a8074f0342183947249eb220cffeda51aa496d0c6a4fbb19978d5909f8d0"
CHECKPOINT_SHA="bc80670ea73a84b79d743fafef1d94bfca7b2faf09ee19b3265054e5d5568367"
JSONL_SHA="cca9aa57c7d06fdf78c7eaeaf01abecffca7b2a025a0d01c356d0bd28224ff3f"
BATCH="pubmed_scaleout_4460"

def replay(archive,rows,excluded,old_dois,tmp):
    with checked_zip(archive,ARCHIVE_SHA) as z:
        require(set(z.namelist())=={"checkpoint.sqlite","publications.jsonl","report.json"},"archive layout")
        m=json.loads(z.read("report.json"))
        require(m["status"]=="SCALEOUT_COMPLETE_STAGING" and m["committed"]==4460 and m["cumulative_pubmed_fetched"]==5000 and m["remaining"]==0 and not m["production_promoted"] and not m["external_verification"],"manifest state")
        p=Path(tmp)/"checkpoint.sqlite"
        p.write_bytes(z.read("checkpoint.sqlite"))
        require(file_sha(p)==CHECKPOINT_SHA==m["checkpoint_sha256"],"checkpoint hash")
        raw=z.read("publications.jsonl")
        require(sha(raw)==JSONL_SHA==m["jsonl_sha256"],"JSONL hash")
    plan=make_plan(rows,excluded)
    with sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
        require([x[0] for x in db.execute("SELECT pmid FROM plan ORDER BY ordinal")]==plan,"plan mismatch")
        scope=json.loads(db.execute("SELECT value FROM metadata WHERE key='scope'").fetchone()[0])
        require(scope==m["scope"] and scope["plan_sha"]==sha(dump(plan).encode()),"scope mismatch")
        require(audit(db,plan,rows)==4460 and db.execute("SELECT count(*) FROM batches").fetchone()[0]==179,"raw coverage")
        records=summarize(db,old_dois)
        require("".join(dump(r)+"\n" for r in records).encode()==raw,"replay mismatch")
    expected={"STAGED_SOURCE_METADATA":4445,"HOLD_AFFILIATION_UNCONFIRMED":7,"HOLD_DOI_MISSING_OR_CONFLICT":8}
    require(dict(Counter(r["backfill_status"] for r in records))==expected==m["status_counts"],"dispositions")
    return records

def apply_record(db,r):
    if r["backfill_status"]=="STAGED_SOURCE_METADATA":
        insert(db,r,batch_id=BATCH,artifact_id=ARTIFACT)
    else:
        db.execute("INSERT INTO backfill_hold VALUES(?,?,?,?,?)",(r["pmid"],r["backfill_status"],BATCH,sha(dump(r).encode()),dump(r)))

def run(membership,staging,scaleout,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False}
    try:
        rows,excluded,old_dois=inputs(membership,staging)
        with tempfile.TemporaryDirectory() as tmp:
            records=replay(scaleout,rows,excluded,old_dois,tmp)
            p=Path(tmp)/"staging.sqlite"
            with checked_zip(staging,STAGING_SHA) as z:
                b=z.read("expanded_staging.sqlite");require(sha(b)==SQLITE_SHA,"baseline hash");p.write_bytes(b)
            db=sqlite3.connect(p);db.row_factory=sqlite3.Row
            try:
                db.execute("PRAGMA foreign_keys=ON")
                before=counts(db)
                require(before=={"publications":559,"authorships":8322,"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"baseline totals")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","baseline integrity")
                changed=("publications","authorships","pubmed_source_details","pubmed_author_evidence","quality_control","collection_status","update_log","backfill_hold")
                unchanged=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'") if r[0] not in changed]
                prior={t:snapshot(db,t) for t in unchanged}
                # Prior rowids stay intact; compare every prior row, including large raw JSON.
                old={t:{r[0]:sha(dump(list(r)[1:]).encode()) for r in db.execute("SELECT rowid,* FROM "+t)} for t in changed}
                with db:
                    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(BATCH,"PubMed",ARTIFACT,ARCHIVE_SHA,len(records),"SCALEOUT_REPLAY_STAGING"))
                    for r in records:apply_record(db,r)
                    db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",(BATCH,"SCALEOUT_INTEGRATION","4460 replayed; 4445 staged, 15 held"))
                    require(prior=={t:snapshot(db,t) for t in unchanged},"prior relations changed")
                    for t,previous in old.items():
                        now={r[0]:sha(dump(list(r)[1:]).encode()) for r in db.execute("SELECT rowid,* FROM "+t) if r[0] in previous}
                        require(now==previous,"prior rows changed: "+t)
                    eligible=[r for r in records if r["backfill_status"]=="STAGED_SOURCE_METADATA"]
                    held=[r for r in records if r["backfill_status"]!="STAGED_SOURCE_METADATA"]
                    after=counts(db)
                    require(after=={"publications":5004,"authorships":8322+sum(len(r["authors"]) for r in eligible),"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"output totals")
                    require(db.execute("SELECT count(*) FROM backfill_hold").fetchone()[0]==16,"hold count")
                    require(db.execute("SELECT count(*) FROM external_qc_disposition").fetchone()[0]==40,"external QC count")
                    pmids={x[0] for x in db.execute("SELECT pmid FROM publications WHERE source='PubMed' UNION ALL SELECT pmid FROM backfill_hold")}
                    require(len(pmids)==5000 and pmids<=set(rows),"PubMed membership")
                    require(not db.execute("PRAGMA foreign_key_check").fetchall() and db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
                    hold_counts=dict(db.execute("SELECT status,count(*) FROM backfill_hold GROUP BY status"))
            finally:db.close()
            final=out/"staging_5004.sqlite"
            with final.open("xb") as f:f.write(p.read_bytes())
            (out/"scaleout_hold.jsonl").write_text("".join(dump(r)+"\n" for r in held),encoding="utf8")
            report.update(status="SCALEOUT_INTEGRATED_STAGING",before=before,after=after,replayed=4460,raw_batches_replayed=179,staged_new=4445,held_new=15,held_total=16,hold_counts=hold_counts,pubmed_fetched=5000,prior_rows_preserved=True,sqlite_sha256=file_sha(final),scope="Source staging only; no independent external verification or promotion")
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="SCALEOUT_INTEGRATED_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging","scaleout","out"):p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.membership,a.staging,a.scaleout,a.out) else 1)
