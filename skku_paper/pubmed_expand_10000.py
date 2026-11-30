"""New 5,000-PMID scope, anchored to the verified 5,000-record baseline."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile

from audit_pubmed_readback import require, norm_pmid, norm_doi
from pubmed_efetch_pilot import sortkey, fetch
from pubmed_backfill import initialize, audit, save_batch, summarize, dump, BATCH
from pubmed_scaleout import inputs as baseline_inputs, make_plan as baseline_plan, restore, checked_zip, file_sha, sha, MEMBERSHIP_SHA

BASELINE_SHA = "1748a8074f0342183947249eb220cffeda51aa496d0c6a4fbb19978d5909f8d0"
CATALOG_SHA = "c6812392c84cad0708a108a57be3657d98b9268db33ad4f4f405122e2164349b"
TARGET = 10000
PRIOR = 5000

def make_plan(rows, excluded):
    plan = sorted(set(rows)-excluded, key=sortkey)[:TARGET-PRIOR]
    require(len(plan)==TARGET-PRIOR and len(set(plan))==len(plan) and not set(plan)&excluded, "new plan coverage")
    return plan

def inputs(membership, staging559, baseline, catalog):
    rows, excluded, old_dois = baseline_inputs(membership, staging559)
    old_plan = baseline_plan(rows, excluded)
    with checked_zip(baseline, BASELINE_SHA) as z, tempfile.TemporaryDirectory() as tmp:
        report=json.loads(z.read("report.json"))
        require(report["status"]=="SCALEOUT_COMPLETE_STAGING" and report["committed"]==4460 and report["cumulative_pubmed_fetched"]==5000 and report["production_promoted"] is False, "baseline state")
        p=Path(tmp)/"prior.sqlite"; p.write_bytes(z.read("checkpoint.sqlite"))
        require(file_sha(p)==report["checkpoint_sha256"], "baseline checkpoint digest")
        with sqlite3.connect(p.as_uri()+"?mode=ro",uri=True) as db:
            require(audit(db,old_plan,rows)==4460,"baseline raw replay")
            prior_records=summarize(db,old_dois)
            replay="".join(dump(r)+"\n" for r in prior_records).encode()
            require(replay==z.read("publications.jsonl") and sha(replay)==report["jsonl_sha256"],"baseline JSONL replay")
        excluded |= set(old_plan)
        old_dois |= {norm_doi(r.get("doi")) for r in prior_records if norm_doi(r.get("doi"))}
    with checked_zip(catalog,CATALOG_SHA) as z, tempfile.TemporaryDirectory() as tmp:
        report=json.loads(z.read("report.json"))
        p=Path(tmp)/"catalog.sqlite"; p.write_bytes(z.read("staging_5004.sqlite"))
        require(file_sha(p)==report["sqlite_sha256"] and report["production_promoted"] is False,"catalog provenance")
        with sqlite3.connect(p.as_uri()+"?mode=ro",uri=True) as db:
            require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok" and not db.execute("PRAGMA foreign_key_check").fetchall(),"catalog integrity")
            pubs=db.execute("SELECT pmid,doi,source,promotion FROM publications").fetchall()
            holds=[json.loads(x[0]) for x in db.execute("SELECT raw_json FROM backfill_hold")]
            require(len(pubs)==5004 and len(holds)==16 and not any(x[3] for x in pubs),"catalog baseline count")
        fetched={norm_pmid(p) for p,d,s,_ in pubs if s=="PubMed"}|{norm_pmid(r["pmid"]) for r in holds}
        require(None not in fetched and len(fetched)==PRIOR and fetched<=set(rows) and fetched<=excluded,"complete prior fetched membership")
        excluded |= {norm_pmid(p) for p,d,s,_ in pubs if norm_pmid(p)} | fetched
        old_dois |= {norm_doi(d) for p,d,s,_ in pubs if norm_doi(d)} | {norm_doi(r.get("doi")) for r in holds if norm_doi(r.get("doi"))}
    return rows,excluded,old_dois,fetched

def run(a):
    require(0<=a.max_batches<=40,"bounded batch budget")
    require(bool(a.resume)==bool(a.resume_sha),"resume requires digest")
    out=Path(a.out); out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    db=None
    try:
        rows,excluded,old_dois,fetched=inputs(a.membership,a.staging559,a.baseline,a.catalog)
        plan=make_plan(rows,excluded)
        scope={"membership_sha":MEMBERSHIP_SHA,"baseline_sha":BASELINE_SHA,"catalog_sha":CATALOG_SHA,"prior_fetched":PRIOR,"target":TARGET,"limit":TARGET-PRIOR,"batch_size":BATCH,"excluded_count":len(excluded),"plan_sha":sha(dump(plan).encode())}
        previous=restore(a.resume,a.resume_sha,out,scope) if a.resume else None
        db=sqlite3.connect(out/"checkpoint.sqlite"); initialize(db,plan,scope)
        before=audit(db,plan,rows)
        if previous:
            require(before==previous["committed"] and sha("".join(dump(r)+"\n" for r in summarize(db,old_dois)).encode())==previous["jsonl_sha256"],"resume replay")
        else: require(before==0,"unexpected checkpoint")
        for i in range(before,min(len(plan),before+a.max_batches*BATCH),BATCH):
            ids=plan[i:i+BATCH]
            try: save_batch(db,i//BATCH,ids,fetch(ids),rows)
            except Exception as exc:
                with db: db.execute("INSERT INTO errors(batch_no,detail) VALUES(?,?)",(i//BATCH,type(exc).__name__))
                raise
        done=audit(db,plan,rows); records=summarize(db,old_dois)
        require(len(records)==done and not {r["pmid"] for r in records}&fetched,"prior PMID overlap")
        path=out/"publications.jsonl"; path.write_text("".join(dump(r)+"\n" for r in records),encoding="utf8")
        report.update(status="SCALEOUT_COMPLETE_STAGING" if done==len(plan) else "CHECKPOINT_PARTIAL",scope=scope,previously_committed=before,newly_committed=done-before,committed=done,cumulative_pubmed_fetched=PRIOR+done,remaining=len(plan)-done,raw_batches=db.execute("SELECT count(*) FROM batches").fetchone()[0],status_counts=dict(Counter(r["backfill_status"] for r in records)),jsonl_sha256=file_sha(path),prior_overlap=0)
    except Exception as exc: report["error"]=type(exc).__name__+": "+str(exc)[:300]
    finally:
        if db is not None: db.close()
    if (out/"checkpoint.sqlite").exists(): report["checkpoint_sha256"]=file_sha(out/"checkpoint.sqlite")
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"] in ("CHECKPOINT_PARTIAL","SCALEOUT_COMPLETE_STAGING")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging559","baseline","catalog","out"): p.add_argument("--"+n,required=True)
    p.add_argument("--max-batches",type=int,default=40)
    p.add_argument("--resume");p.add_argument("--resume-sha")
    raise SystemExit(0 if run(p.parse_args()) else 1)
