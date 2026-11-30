"""Bounded generic PubMed expansion with explicit pinned artifact chain."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import sqlite3
import subprocess
import tempfile

import pubmed_expand_11000 as base
from pubmed_scaleout import checked_zip, file_sha, sha
from pubmed_backfill import initialize, audit, save_batch, summarize, dump, BATCH
from audit_pubmed_readback import require, norm_doi
from pubmed_efetch_pilot import sortkey
from recover_pubmed_8000 import fetch_with_cap
from publication_date_qc import normalize

BASELINE = [
    ("membership",15323425452,"1065b382eb2cead2e862622afdb5f36fa71b10a784527bede806630bd45a9b57"),
    ("staging559",15323758009,"30cdccf8307ac37123382779e3bbe2d9d0d191bb9330f18bf1f548db5cf3d429"),
    ("baseline",15324472840,"1748a8074f0342183947249eb220cffeda51aa496d0c6a4fbb19978d5909f8d0"),
    ("catalog",15324044743,"c6812392c84cad0708a108a57be3657d98b9268db33ad4f4f405122e2164349b"),
    ("final",15337358300,"97ff650738d9732788c5961ede5af31fad764afe33279c5cf1619891c581f12a"),
]
FIXED = [
    {"target":11000,"artifact_id":15348046473,"sha256":"ecbfa13915171a10161f9d2ba339d72ed8d215a25c9a58fd5e9825dff122ae60"},
    {"target":12000,"artifact_id":15348481009,"sha256":"ad8d017a50d8fc32d45def162a9401894b67985c7e51d073439c23456e0d6896"},
    {"target":13000,"artifact_id":15348412476,"sha256":"eab6fd6786ccb74fdfd4f60e21a6564696bd79c7282621d8c73f65046b48d6c6"},
]
POPULATION=26174

def validate_chain(extra):
    require(isinstance(extra,list) and len(extra)<=14,"bounded manifest")
    chain=FIXED+extra
    ids={x[1] for x in BASELINE}
    total=10000
    for x in chain:
        require(isinstance(x,dict) and set(x)=={"target","artifact_id","sha256"},"manifest fields")
        require(type(x["target"]) is int and x["target"]==min(total+1000,POPULATION),"manifest sequence")
        require(total<POPULATION and type(x["artifact_id"]) is int and x["artifact_id"]>0 and x["artifact_id"] not in ids,"artifact ID")
        require(isinstance(x["sha256"],str) and re.fullmatch("[a-f0-9]{64}",x["sha256"]),"artifact digest")
        ids.add(x["artifact_id"]);total=x["target"]
    return chain

def plan_next(rows, excluded, limit):
    plan=sorted(set(rows)-set(excluded),key=sortkey)[:limit]
    require(0<limit<=1000 and len(plan)==limit and not set(plan)&set(excluded),"plan coverage")
    return plan

def plan_for_target(rows, excluded, fetched, target):
    require(set(fetched)<=set(rows) and set(fetched)<=set(excluded),"fetched membership")
    if target==POPULATION:
        # Catalog-only PMIDs are not evidence of PubMed EFetch. Preserve historical
        # plans for prior replay; reconcile these aliases only in the final batch.
        require(len(rows)==POPULATION,"pinned population count")
        return plan_next(rows,fetched,target-len(fetched))
    return plan_next(rows,excluded,target-len(fetched))

def date_rows(records):
    result=[]
    for x in records:
        if x["record_status"]=="METADATA_ONLY":
            _,_,c,basis,status=normalize(x["publication_dates"])
        else:
            c=None;basis="UNKNOWN";status="HOLD_UNSUPPORTED_RECORD"
        result.append({"pmid":x["pmid"],"date_status":status,"selected":c,"basis":basis,"source_status":x["backfill_status"]})
    return result

def jsonl(rows):
    return "".join(dump(x)+"\n" for x in rows).encode()

def download(repo,artifact_id,digest,path):
    require(re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+",repo) is not None,"repository")
    with path.open("xb") as f:
        subprocess.run(["gh","api",f"repos/{repo}/actions/artifacts/{artifact_id}/zip"],stdout=f,check=True,timeout=240)
    require(file_sha(path)==digest,"download digest")

def replay(archive,digest,rows,excluded,old_dois,fetched,target,expected_scope=None,partial=False):
    plan=plan_for_target(rows,excluded,fetched,target)
    with checked_zip(archive,digest) as z,tempfile.TemporaryDirectory() as tmp:
        r=json.loads(z.read("report.json"))
        require(r["status"]==("CHECKPOINT_PARTIAL" if partial else "SCALEOUT_COMPLETE_STAGING") and r["production_promoted"] is False,"prior state")
        require(r["scope"]["plan_sha"]==sha(dump(plan).encode()) and r["scope"]["prior_fetched"]==len(fetched) and r["scope"]["target"]==target,"prior plan")
        if expected_scope is not None: require(r["scope"]==expected_scope,"resume scope")
        p=Path(tmp)/"prior.sqlite";p.write_bytes(z.read("checkpoint.sqlite"))
        require(file_sha(p)==r["checkpoint_sha256"],"checkpoint digest")
        with sqlite3.connect(p.as_uri()+"?mode=ro",uri=True) as db:
            done=audit(db,plan,rows)
            records=summarize(db,old_dois)
        require(done==r["committed"] and r["cumulative_pubmed_fetched"]==len(fetched)+done and (done<len(plan) if partial else done==len(plan)),"prior count")
        raw=jsonl(records); dates=jsonl(date_rows(records))
        require(raw==z.read("publications.jsonl") and sha(raw)==r["jsonl_sha256"],"prior JSONL replay")
        require(dates==z.read("date_qc.jsonl") and sha(dates)==r["date_qc_sha256"],"prior date replay")
        ids={x["pmid"] for x in records}
        require(len(ids)==done and ids==set(plan[:done]) and not ids&fetched,"prior identity")
        return records,p.read_bytes(),done

def run(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False,"committed":0}
    db=None
    try:
        chain=validate_chain(json.loads(a.extra))
        require(0<=a.max_batches<=40,"batch limit")
        require(bool(a.resume_id)==bool(a.resume_sha),"resume pair")
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            for name,aid,digest in BASELINE:
                p=d/(name+".zip");download(a.repo,aid,digest,p);setattr(a,name,str(p))
            rows,excluded,old_dois,fetched=base.inputs(a)
            for entry in chain:
                p=d/("expansion"+str(entry["target"])+".zip")
                download(a.repo,entry["artifact_id"],entry["sha256"],p)
                records,_,_=replay(p,entry["sha256"],rows,excluded,old_dois,fetched,entry["target"])
                ids={x["pmid"] for x in records};fetched|=ids;excluded|=ids
                old_dois|={norm_doi(x.get("doi")) for x in records if norm_doi(x.get("doi"))}
                require(len(fetched)==entry["target"] and fetched<=set(rows),"cumulative identity")
                p.unlink()
            target=min(len(fetched)+1000,POPULATION)
            require(a.target==target and target>len(fetched),"target mismatch or complete")
            plan=plan_for_target(rows,excluded,fetched,target)
            scope={"prior_chain":chain,"prior_fetched":len(fetched),"target":target,"plan_sha":sha(dump(plan).encode()),"batch_size":BATCH,"membership_archive_sha":BASELINE[0][2]}
            before=0
            if a.resume_id:
                require(a.resume_id>0 and a.resume_id not in {x["artifact_id"] for x in chain} and a.resume_id not in {x[1] for x in BASELINE} and re.fullmatch("[a-f0-9]{64}",a.resume_sha),"resume identity")
                p=d/"resume.zip";download(a.repo,a.resume_id,a.resume_sha,p)
                _,checkpoint,before=replay(p,a.resume_sha,rows,excluded,old_dois,fetched,target,scope,True)
                (out/"checkpoint.sqlite").write_bytes(checkpoint)
            db=sqlite3.connect(out/"checkpoint.sqlite");initialize(db,plan,scope)
            require(audit(db,plan,rows)==before,"initial checkpoint")
            require(before%BATCH==0,"resume boundary")
            for i in range(before,min(len(plan),before+a.max_batches*BATCH),BATCH):
                try:
                    save_batch(db,i//BATCH,plan[i:i+BATCH],fetch_with_cap(plan[i:i+BATCH]),rows)
                except Exception as exc:
                    with db: db.execute("INSERT INTO errors(batch_no,detail) VALUES(?,?)",(i//BATCH,type(exc).__name__))
                    report["error"]=type(exc).__name__+": "+str(exc)[:200];break
            done=audit(db,plan,rows);records=summarize(db,old_dois);dates=date_rows(records)
            ids={x["pmid"] for x in records}
            require(len(ids)==done and not ids&fetched and ids==set(plan[:done]),"new identity")
            for name,data in (("publications.jsonl",records),("date_qc.jsonl",dates)):
                (out/name).write_bytes(jsonl(data))
            report.update(status="SCALEOUT_COMPLETE_STAGING" if done==len(plan) and "error" not in report else "CHECKPOINT_PARTIAL",scope=scope,previously_committed=before,newly_committed=done-before,committed=done,cumulative_pubmed_fetched=len(fetched)+done,remaining=len(plan)-done,prior_overlap=0,raw_batches=db.execute("SELECT count(*) FROM batches").fetchone()[0],source_status_counts=dict(Counter(x["backfill_status"] for x in records)),date_status_counts=dict(Counter(x["date_status"] for x in dates)),joint_qc_pass=sum(x["source_status"]=="STAGED_SOURCE_METADATA" and x["date_status"].startswith("IN_SCOPE") for x in dates),jsonl_sha256=file_sha(out/"publications.jsonl"),date_qc_sha256=file_sha(out/"date_qc.jsonl"))
    except Exception as exc:
        report["error"]=type(exc).__name__+": "+str(exc)[:200]
    finally:
        if db is not None:db.close()
    if (out/"checkpoint.sqlite").exists():report["checkpoint_sha256"]=file_sha(out/"checkpoint.sqlite")
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="SCALEOUT_COMPLETE_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--repo",required=True);p.add_argument("--target",required=True,type=int)
    p.add_argument("--extra",default="[]");p.add_argument("--out",required=True)
    p.add_argument("--max-batches",type=int,default=40)
    p.add_argument("--resume-id",type=int,default=0);p.add_argument("--resume-sha",default="")
    raise SystemExit(0 if run(p.parse_args()) else 1)
