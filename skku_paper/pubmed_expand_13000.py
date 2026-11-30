"""Collect next 1000 pinned PubMed IDs; preserve prior raw evidence."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile
import pubmed_expand_10000 as prior
import pubmed_expand_12000 as prev
from pubmed_scaleout import checked_zip, file_sha, sha
from pubmed_backfill import initialize, audit, save_batch, summarize, dump, BATCH
from audit_pubmed_readback import require, norm_doi
from pubmed_efetch_pilot import sortkey
from recover_pubmed_8000 import fetch_with_cap
from publication_date_qc import normalize

EXPANSION_SHA = "ad8d017a50d8fc32d45def162a9401894b67985c7e51d073439c23456e0d6896"
LIMIT = 1000

def plan_next(rows, excluded, limit=LIMIT):
    plan = sorted(set(rows) - set(excluded), key=sortkey)[:limit]
    require(len(plan)==limit and not set(plan)&set(excluded), "next plan coverage")
    return plan

def inputs(a):
    rows, excluded, old_dois, fetched = prev.inputs(a)
    old_plan = prev.plan_next(rows, excluded)
    with checked_zip(a.expansion12000, EXPANSION_SHA) as z, tempfile.TemporaryDirectory() as tmp:
        r=json.loads(z.read("report.json"))
        require(r["status"]=="SCALEOUT_COMPLETE_STAGING" and r["committed"]==1000 and r["cumulative_pubmed_fetched"]==12000 and r["production_promoted"] is False and r["prior_overlap"]==0,"prior expansion state")
        require(r["scope"]["plan_sha"]==sha(dump(old_plan).encode()),"prior plan digest")
        p=Path(tmp)/"prior.sqlite"
        p.write_bytes(z.read("checkpoint.sqlite"))
        require(file_sha(p)==r["checkpoint_sha256"],"prior checkpoint digest")
        with sqlite3.connect(p.as_uri()+"?mode=ro",uri=True) as db:
            require(audit(db,old_plan,rows)==1000,"prior XML replay")
            records=summarize(db,old_dois)
            replay="".join(dump(x)+"\n" for x in records).encode()
            require(replay==z.read("publications.jsonl") and sha(replay)==r["jsonl_sha256"],"prior JSONL replay")
        require(sha(z.read("date_qc.jsonl"))==r["date_qc_sha256"],"prior date digest")
        require(len({x["pmid"] for x in records})==1000 and {x["pmid"] for x in records}==set(old_plan),"prior identity")
        require(not set(old_plan)&fetched,"prior overlap")
        fetched=fetched|set(old_plan)
        require(len(fetched)==12000 and fetched<=set(rows),"prior total membership")
        excluded=excluded|fetched
        old_dois=old_dois|{norm_doi(x.get("doi")) for x in records if norm_doi(x.get("doi"))}
    return rows,excluded,old_dois,fetched

def run(a):
    require(0<=a.max_batches<=LIMIT//BATCH,"batch limit")
    out=Path(a.out)
    out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False,"committed":0}
    db=None
    try:
        rows,excluded,old_dois,fetched=inputs(a)
        plan=plan_next(rows,excluded)
        scope={"prior_expansion_sha":EXPANSION_SHA,"prior_fetched":12000,"target":13000,"plan_sha":sha(dump(plan).encode()),"batch_size":BATCH,"membership_archive_sha":prior.MEMBERSHIP_SHA}
        db=sqlite3.connect(out/"checkpoint.sqlite")
        initialize(db,plan,scope)
        require(audit(db,plan,rows)==0,"unexpected initial state")
        for i in range(0,min(len(plan),a.max_batches*BATCH),BATCH):
            try:
                save_batch(db,i//BATCH,plan[i:i+BATCH],fetch_with_cap(plan[i:i+BATCH]),rows)
            except Exception as exc:
                with db: db.execute("INSERT INTO errors(batch_no,detail) VALUES(?,?)",(i//BATCH,type(exc).__name__))
                report["error"]=type(exc).__name__+": "+str(exc)[:200]
                break
        done=audit(db,plan,rows)
        records=summarize(db,old_dois)
        ids={x["pmid"] for x in records}
        require(len(ids)==done and not ids&fetched and ids==set(plan[:done]),"new identity reconciliation")
        dates=[]
        for x in records:
            if x["record_status"]=="METADATA_ONLY":
                i,e,c,basis,status=normalize(x["publication_dates"])
            else:
                i=e=c=None
                basis="UNKNOWN"
                status="HOLD_UNSUPPORTED_RECORD"
            dates.append({"pmid":x["pmid"],"date_status":status,"selected":c,"basis":basis,"source_status":x["backfill_status"]})
        for name,data in (("publications.jsonl",records),("date_qc.jsonl",dates)):
            (out/name).write_text("".join(dump(x)+"\n" for x in data),encoding="utf8")
        report.update(status="SCALEOUT_COMPLETE_STAGING" if done==LIMIT and "error" not in report else "CHECKPOINT_PARTIAL",scope=scope,committed=done,cumulative_pubmed_fetched=12000+done,remaining=LIMIT-done,prior_overlap=0,raw_batches=db.execute("SELECT count(*) FROM batches").fetchone()[0],source_status_counts=dict(Counter(x["backfill_status"] for x in records)),date_status_counts=dict(Counter(x["date_status"] for x in dates)),joint_qc_pass=sum(x["source_status"]=="STAGED_SOURCE_METADATA" and x["date_status"].startswith("IN_SCOPE") for x in dates),jsonl_sha256=file_sha(out/"publications.jsonl"),date_qc_sha256=file_sha(out/"date_qc.jsonl"))
    except Exception as exc:
        report["error"]=type(exc).__name__+": "+str(exc)[:200]
    finally:
        if db is not None: db.close()
    if (out/"checkpoint.sqlite").exists(): report["checkpoint_sha256"]=file_sha(out/"checkpoint.sqlite")
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="SCALEOUT_COMPLETE_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging559","baseline","catalog","final","expansion11000","expansion12000","out"): p.add_argument("--"+n,required=True)
    p.add_argument("--max-batches",type=int,default=40)
    raise SystemExit(0 if run(p.parse_args()) else 1)
