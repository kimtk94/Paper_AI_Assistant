"""Bounded restartable PubMed metadata backfill; immutable inputs and transactional raw evidence."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
from audit_pubmed_readback import read_zip,require,norm_pmid,norm_doi
from pubmed_efetch_pilot import load_memberships,fetch,parse_batch,sortkey
from integrate_external_qc import sha

STAGING_SHA="63a74f193739aa0039085d9d09b078bc2b65e626809067ef9c66b9a3fc6ea746"
SQLITE_SHA="a4ea81b79e08af10ba138b7d819560f669797dc5a406e73db3d5a822fd764194"
MEMBERSHIP_ARCHIVE_SHA="1065b382eb2cead2e862622afdb5f36fa71b10a784527bede806630bd45a9b57"
LIMIT=500
BATCH=25
def dump(x): return json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(",",":"))
def inputs(membership,staging):
    rows=load_memberships(membership)
    with read_zip(staging,STAGING_SHA) as z,tempfile.TemporaryDirectory() as tmp:
        b=z.read("staging_qc.sqlite"); m=json.loads(z.read("report.json"))
        require(sha(b)==SQLITE_SHA==m["sqlite_sha256"] and m["status"]=="EXTERNAL_QC_INTEGRATED_STAGING" and not m["production_promoted"],"staging provenance")
        p=Path(tmp)/"source.sqlite";p.write_bytes(b)
        db=sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True)
        try:
            require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","source integrity")
            old=db.execute("SELECT pmid,doi,promotion FROM publications").fetchall()
            require(len(old)==60 and not any(x[2] for x in old),"unexpected source catalog")
        finally: db.close()
    excluded={norm_pmid(p) for p,d,_ in old if norm_pmid(p)}
    old_dois={norm_doi(d) for p,d,_ in old if norm_doi(d)}
    return rows,excluded,old_dois

def plan_ids(rows,excluded,limit=LIMIT):
    return sorted(set(rows)-set(excluded),key=sortkey)[:limit]

def initialize(db,plan,scope):
    db.executescript("""
    PRAGMA foreign_keys=ON;
    CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS plan(ordinal INTEGER PRIMARY KEY,pmid TEXT NOT NULL UNIQUE);
    CREATE TABLE IF NOT EXISTS batches(batch_no INTEGER PRIMARY KEY,request_json TEXT NOT NULL,raw BLOB NOT NULL,raw_sha256 TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS records(pmid TEXT PRIMARY KEY REFERENCES plan(pmid),batch_no INTEGER NOT NULL REFERENCES batches(batch_no),payload TEXT NOT NULL,payload_sha256 TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS errors(error_id INTEGER PRIMARY KEY,batch_no INTEGER,detail TEXT NOT NULL);
    """)
    with db:
        meta=db.execute("SELECT value FROM metadata WHERE key='scope'").fetchone()
        if meta:
            require(meta[0]==dump(scope),"checkpoint scope mismatch")
            require([r[0] for r in db.execute("SELECT pmid FROM plan ORDER BY ordinal")]==plan,"checkpoint plan mismatch")
        else:
            require(not db.execute("SELECT count(*) FROM plan").fetchone()[0],"unexpected checkpoint plan")
            db.execute("INSERT INTO metadata VALUES('scope',?)",(dump(scope),))
            db.executemany("INSERT INTO plan VALUES(?,?)",enumerate(plan))

def parse_records(raw,ids,rows):
    return parse_batch(raw,ids,rows,{p:"backfill" for p in ids})

def audit(db,plan,rows):
    require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok" and not db.execute("PRAGMA foreign_key_check").fetchall(),"checkpoint integrity")
    seen=0
    for number,request,raw,digest in db.execute("SELECT batch_no,request_json,raw,raw_sha256 FROM batches ORDER BY batch_no"):
        ids=plan[seen:seen+BATCH]
        require(number==seen//BATCH and json.loads(request)==ids and ids and sha(raw)==digest,"raw checkpoint mismatch")
        expected=parse_records(raw,ids,rows)
        actual={p:(payload,h) for p,payload,h in db.execute("SELECT pmid,payload,payload_sha256 FROM records WHERE batch_no=?",(number,))}
        require(len(actual)==len(expected),"batch record count mismatch")
        for r in expected:
            payload=dump(r)
            require(actual.get(r["pmid"])==(payload,sha(payload.encode())),"record replay mismatch")
        seen+=len(ids)
    require(db.execute("SELECT count(*) FROM records").fetchone()[0]==seen,"orphan record")
    return seen

def save_batch(db,number,ids,raw,rows):
    records=parse_records(raw,ids,rows)
    with db:
        db.execute("INSERT INTO batches VALUES(?,?,?,?)",(number,dump(ids),raw,sha(raw)))
        for r in records:
            p=dump(r)
            db.execute("INSERT INTO records VALUES(?,?,?,?)",(r["pmid"],number,p,sha(p.encode())))

def summarize(db,old_dois):
    rows=[json.loads(p) for p, in db.execute("SELECT payload FROM records JOIN plan USING(pmid) ORDER BY ordinal")]
    valid=Counter(r.get("doi") for r in rows if r.get("doi_status")=="VALID_SINGLE" and r.get("doi"))
    result=[]
    for r in rows:
        doi=r.get("doi")
        if r["record_status"]!="METADATA_ONLY": status="HOLD_UNSUPPORTED_RECORD"
        elif r.get("doi_status")!="VALID_SINGLE": status="HOLD_DOI_MISSING_OR_CONFLICT"
        elif doi in old_dois: status="HOLD_EXISTING_CATALOG_DOI"
        elif valid[doi]>1: status="HOLD_BATCH_DOI_DUPLICATE"
        elif r.get("affiliation_status")!="EXPLICIT_SKKU_PHRASE": status="HOLD_AFFILIATION_UNCONFIRMED"
        else: status="STAGED_SOURCE_METADATA"
        result.append(dict(r,backfill_status=status))
    return result

def run(membership,staging,out,max_batches):
    require(0<=max_batches<=LIMIT//BATCH,"invalid batch budget")
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    db=None
    try:
        rows,excluded,old_dois=inputs(membership,staging)
        plan=plan_ids(rows,excluded)
        require(len(plan)==LIMIT and not set(plan)&excluded,"plan coverage")
        scope={"membership_sha":MEMBERSHIP_ARCHIVE_SHA,"staging_sha":STAGING_SHA,"limit":LIMIT,"batch_size":BATCH,"plan_sha":sha(dump(plan).encode()),"excluded_pmid_count":len(excluded)}
        db=sqlite3.connect(out/"checkpoint.sqlite")
        initialize(db,plan,scope)
        before=audit(db,plan,rows); fetched=0
        for i in range(before,len(plan),BATCH):
            if fetched>=max_batches: break
            ids=plan[i:i+BATCH]
            try:
                raw=fetch(ids); save_batch(db,i//BATCH,ids,raw,rows)
                fetched+=1
            except Exception as exc:
                with db: db.execute("INSERT INTO errors(batch_no,detail) VALUES(?,?)",(i//BATCH,type(exc).__name__+": "+str(exc)[:300]))
                raise
        done=audit(db,plan,rows)
        records=summarize(db,old_dois)
        output=out/"publications.jsonl"; tmp=out/"publications.jsonl.tmp"
        tmp.write_text("".join(dump(r)+"\n" for r in records),encoding="utf8");tmp.replace(output)
        report.update(status="BACKFILL_COMPLETE_STAGING" if done==len(plan) else "CHECKPOINT_PARTIAL",scope=scope,previously_committed=before,newly_committed=done-before,committed=done,remaining=len(plan)-done,api_batches=fetched,raw_batches=db.execute("SELECT count(*) FROM batches").fetchone()[0],metadata_articles=sum(r["record_status"]=="METADATA_ONLY" for r in records),status_counts=dict(Counter(r["backfill_status"] for r in records)),doi_status=dict(Counter(r.get("doi_status","NOT_APPLICABLE") for r in records)),explicit_affiliation=sum(r.get("affiliation_status")=="EXPLICIT_SKKU_PHRASE" for r in records),author_rows=sum(len(r.get("authors",[])) for r in records),abstract_present=sum(bool(r.get("abstract_sections")) for r in records),canonical_year_present=sum(r.get("canonical_year") is not None for r in records),jsonl_sha256=sha(output.read_bytes()))
    except Exception as exc:
        report["error"]=type(exc).__name__+": "+str(exc)[:500]
    finally:
        if db is not None: db.close()
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"] in ("CHECKPOINT_PARTIAL","BACKFILL_COMPLETE_STAGING")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging","out"): p.add_argument("--"+n,required=True)
    p.add_argument("--max-batches",type=int,default=20)
    a=p.parse_args();raise SystemExit(0 if run(a.membership,a.staging,a.out,a.max_batches) else 1)
