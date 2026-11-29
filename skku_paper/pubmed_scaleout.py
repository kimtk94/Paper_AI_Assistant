"""Scale PubMed to 5,000 fetched PMIDs with pinned cross-run checkpoint restore."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
import zipfile
from audit_pubmed_readback import require,norm_pmid,norm_doi
from pubmed_efetch_pilot import load_memberships,fetch,sortkey
from pubmed_backfill import initialize,audit,save_batch,summarize,dump,BATCH

STAGING_SHA="30cdccf8307ac37123382779e3bbe2d9d0d191bb9330f18bf1f548db5cf3d429"
SQLITE_SHA="b8161fab9fe03df579da641a5f13ee2913f2c088f85afcdbbd29216240e0b627"
MEMBERSHIP_SHA="1065b382eb2cead2e862622afdb5f36fa71b10a784527bede806630bd45a9b57"
PRIOR_FETCHED=540
TARGET=5000
LIMIT=TARGET-PRIOR_FETCHED
MAX_BYTES=600_000_000
def sha(b): return hashlib.sha256(b).hexdigest()
def file_sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
def checked_zip(path,digest):
    require(file_sha(path)==digest,"archive digest mismatch")
    z=zipfile.ZipFile(path)
    require(len(z.namelist())==len(set(z.namelist())) and sum(x.file_size for x in z.infolist())<MAX_BYTES,"archive cap/manifest")
    require(z.testzip() is None,"archive CRC")
    return z
def inputs(membership,staging):
    rows=load_memberships(membership)
    with checked_zip(staging,STAGING_SHA) as z,tempfile.TemporaryDirectory() as tmp:
        b=z.read("expanded_staging.sqlite");m=json.loads(z.read("report.json"))
        require(sha(b)==SQLITE_SHA==m["sqlite_sha256"] and m["status"]=="BACKFILL_INTEGRATED_STAGING" and m["production_promoted"] is False,"staging provenance")
        p=Path(tmp)/"source.sqlite";p.write_bytes(b)
        db=sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True)
        try:
            require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","source integrity")
            old=db.execute("SELECT pmid,doi,source,promotion FROM publications").fetchall()
            hold=[json.loads(x[0]) for x in db.execute("SELECT raw_json FROM backfill_hold")]
            require(len(old)==559 and len(hold)==1 and not any(x[3] for x in old),"prior population")
        finally: db.close()
    fetched={norm_pmid(p) for p,d,s,_ in old if s=="PubMed"}|{norm_pmid(r["pmid"]) for r in hold}
    require(None not in fetched and len(fetched)==PRIOR_FETCHED and fetched<=set(rows),"prior PMID coverage")
    excluded=fetched|{norm_pmid(p) for p,d,s,_ in old if norm_pmid(p)}
    old_dois={norm_doi(d) for p,d,s,_ in old if norm_doi(d)}|{norm_doi(r.get("doi")) for r in hold if norm_doi(r.get("doi"))}
    return rows,excluded,old_dois

def make_plan(rows,excluded):
    plan=sorted(set(rows)-set(excluded),key=sortkey)[:LIMIT]
    require(len(plan)==LIMIT and not set(plan)&excluded,"plan coverage")
    return plan

def restore(archive,digest,out,scope):
    require(not (out/"checkpoint.sqlite").exists(),"refuse overwrite checkpoint")
    with checked_zip(archive,digest) as z:
        require(set(z.namelist())=={"checkpoint.sqlite","report.json","publications.jsonl"},"resume archive layout")
        m=json.loads(z.read("report.json"))
        require(m["status"] in ("CHECKPOINT_PARTIAL","SCALEOUT_COMPLETE_STAGING") and m["scope"]==scope and m["production_promoted"] is False,"resume scope/state")
        require(sha(z.read("publications.jsonl"))==m["jsonl_sha256"],"resume JSONL digest")
        b=z.read("checkpoint.sqlite");require(sha(b)==m["checkpoint_sha256"],"resume checkpoint digest")
        with (out/"checkpoint.sqlite").open("xb") as f:f.write(b)
    return m

def run(membership,staging,out,max_batches,resume=None,resume_sha=None):
    require(0<=max_batches<=40,"bounded run budget")
    require(bool(resume)==bool(resume_sha),"resume requires pinned digest")
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    db=None
    try:
        rows,excluded,old_dois=inputs(membership,staging);plan=make_plan(rows,excluded)
        scope={"membership_sha":MEMBERSHIP_SHA,"staging_sha":STAGING_SHA,"prior_fetched":PRIOR_FETCHED,"target":TARGET,"limit":LIMIT,"batch_size":BATCH,"excluded_count":len(excluded),"plan_sha":sha(dump(plan).encode())}
        previous=restore(resume,resume_sha,out,scope) if resume else None
        db=sqlite3.connect(out/"checkpoint.sqlite");initialize(db,plan,scope)
        before=audit(db,plan,rows)
        if previous:
            require(before==previous["committed"],"resume count mismatch")
            prior=summarize(db,old_dois)
            require(sha("".join(dump(r)+"\n" for r in prior).encode())==previous["jsonl_sha256"],"resume content replay mismatch")
        else:require(before==0,"unexpected initial checkpoint")
        fetched=0
        for i in range(before,len(plan),BATCH):
            if fetched>=max_batches:break
            ids=plan[i:i+BATCH]
            try:
                raw=fetch(ids);save_batch(db,i//BATCH,ids,raw,rows);fetched+=1
            except Exception as exc:
                with db:db.execute("INSERT INTO errors(batch_no,detail) VALUES(?,?)",(i//BATCH,type(exc).__name__+": "+str(exc)[:300]))
                raise
        done=audit(db,plan,rows);records=summarize(db,old_dois)
        path=out/"publications.jsonl";path.write_text("".join(dump(r)+"\n" for r in records),encoding="utf8")
        report.update(status="SCALEOUT_COMPLETE_STAGING" if done==len(plan) else "CHECKPOINT_PARTIAL",scope=scope,restored=bool(previous),resume_archive_sha256=resume_sha,previously_committed=before,newly_committed=done-before,committed=done,cumulative_pubmed_fetched=PRIOR_FETCHED+done,remaining=len(plan)-done,api_batches=fetched,raw_batches=db.execute("SELECT count(*) FROM batches").fetchone()[0],metadata_articles=sum(r["record_status"]=="METADATA_ONLY" for r in records),status_counts=dict(Counter(r["backfill_status"] for r in records)),author_rows=sum(len(r.get("authors",[])) for r in records),abstract_present=sum(bool(r.get("abstract_sections")) for r in records),jsonl_sha256=file_sha(path))
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:500]
    finally:
        if db is not None:db.close()
    if (out/"checkpoint.sqlite").exists():report["checkpoint_sha256"]=file_sha(out/"checkpoint.sqlite")
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"] in ("CHECKPOINT_PARTIAL","SCALEOUT_COMPLETE_STAGING")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging","out"):p.add_argument("--"+n,required=True)
    p.add_argument("--max-batches",type=int,default=20)
    p.add_argument("--resume");p.add_argument("--resume-sha")
    a=p.parse_args();raise SystemExit(0 if run(a.membership,a.staging,a.out,a.max_batches,a.resume,a.resume_sha) else 1)
