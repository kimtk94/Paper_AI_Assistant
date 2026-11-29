"""Append verified external QC evidence to a copy of unified staging; never promote."""
import argparse
from collections import Counter,defaultdict
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
from audit_pubmed_readback import read_zip,require
from pubmed_external_qc import crossref,europe
from build_unified_staging import snapshot

DB_SHA="691ca01826636f0d2582c4a82b9128fe27721916e76d8f01e68436b4f3bf7223"
SQLITE_SHA="909c4e14dd4a1e2597ef053385217a323f90ec8b83d553830c447cd3b00384df"
QC_SHA="f6a96da5b276ae5b48e3bd62f1dd5c1abec114296d7833876bcb7eca493f8240"
QC_JSONL_SHA="45eb95731bc0966bc67538de262df8b4e1082632b0253e557e4c0410c7ee994d"
AID=15323378238
BATCH="pubmed_external_qc"
def sha(b): return hashlib.sha256(b).hexdigest()
def dump(x): return json.dumps(x,ensure_ascii=False,sort_keys=True)

def classify(entries):
    require(len(entries)==2 and {x["source"] for x in entries}=={"Crossref","EuropePMC"},"missing or duplicate source")
    by={x["source"]:x["status"] for x in entries}
    holds=sorted(x["source"]+":"+x["status"] for x in entries if x["status"].startswith("HOLD") or x["status"]=="SOURCE_ERROR")
    if holds: status="HOLD_CONFLICT_OR_ERROR"
    elif by["Crossref"]=="PUBLISHER_DOI_TITLE_EXPLICIT_SKKU": status="PUBLISHER_CROSSCHECK_PASS"
    else: status="AFFILIATION_NOT_INDEPENDENTLY_CONFIRMED"
    return status,holds

def replay(z,pubs):
    manifest=json.loads(z.read("report.json"))
    raw=z.read("external_qc.jsonl")
    require(sha(raw)==QC_JSONL_SHA==manifest["qc_sha256"],"QC JSONL SHA mismatch")
    require(manifest["status"]=="EXTERNAL_QC_EXECUTED" and manifest["production_promoted"] is False and manifest["fulltext_reviewed"]==0,"unsafe manifest")
    entries=[json.loads(l) for l in raw.splitlines()]
    require(len(entries)==80 and manifest["source_checks"]==80 and manifest["requested"]==40,"QC count")
    seen=set(); files=set(); grouped=defaultdict(list)
    for e in entries:
        p=e["pmid"]; source=e["source"]
        require(p in pubs and source in ("Crossref","EuropePMC") and (p,source) not in seen,"unexpected or duplicate identity")
        require(e["doi"]==pubs[p]["doi"],"source DOI mismatch")
        name=f"{p}_{source}.json"
        require(e["raw_file"]==name and name not in files,"raw name mismatch")
        b=z.read(name); require(sha(b)==e["raw_sha256"],"raw SHA mismatch")
        require(e["http_status"] in (200,404),"unexpected HTTP status")
        status,evidence=("NOT_FOUND",[]) if e["http_status"]==404 else (crossref if source=="Crossref" else europe)(pubs[p],json.loads(b))
        require((status,evidence)==(e["status"],e["affiliation_evidence"]),"QC verdict/evidence replay mismatch")
        grouped[p].append(e);seen.add((p,source));files.add(name)
    require(set(grouped)==set(pubs) and set(z.namelist())==files|{"report.json","external_qc.jsonl"},"QC archive coverage")
    require(manifest["status_counts"]=={s:dict(Counter(e["status"] for e in entries if e["source"]==s)) for s in ("Crossref","EuropePMC")},"status totals")
    summary=Counter(classify(x)[0] for x in grouped.values())
    require(summary=={"PUBLISHER_CROSSCHECK_PASS":19,"AFFILIATION_NOT_INDEPENDENTLY_CONFIRMED":14,"HOLD_CONFLICT_OR_ERROR":7},"disposition mismatch")
    require(manifest["publisher_affiliation_without_conflicts"]==19 and manifest["records_with_conflicts_or_errors"]==7 and manifest["publisher_unverified_or_held"]==21,"manifest disposition mismatch")
    require(manifest["publisher_affiliation_evidence"]==sum(e["status"]=="PUBLISHER_DOI_TITLE_EXPLICIT_SKKU" for e in entries) and manifest["mirror_affiliation_evidence"]==sum(e["status"]=="MED_MIRROR_ID_TITLE_SKKU" for e in entries),"manifest evidence totals")
    return entries,grouped,dict(summary)

def schema(db):
    db.executescript("""
    CREATE TABLE external_qc_disposition(
      paper_id TEXT PRIMARY KEY REFERENCES publications(paper_id),
      batch_id TEXT NOT NULL REFERENCES collection_status(batch_id),
      status TEXT NOT NULL CHECK(status IN ('PUBLISHER_CROSSCHECK_PASS','AFFILIATION_NOT_INDEPENDENTLY_CONFIRMED','HOLD_CONFLICT_OR_ERROR')),
      crossref_status TEXT NOT NULL, europepmc_status TEXT NOT NULL,
      hold_reasons_json TEXT NOT NULL,
      publisher_affiliation_confirmed INTEGER NOT NULL CHECK(publisher_affiliation_confirmed IN (0,1)),
      CHECK(publisher_affiliation_confirmed=(status='PUBLISHER_CROSSCHECK_PASS'))
    );
    CREATE VIEW external_qc_dashboard AS
      SELECT (SELECT count(*) FROM publications) AS staged_publications,
       (SELECT count(*) FROM external_qc_disposition) AS evaluated_pubmed,
       (SELECT count(*) FROM external_qc_disposition WHERE publisher_affiliation_confirmed=1) AS publisher_crosscheck_pass,
       (SELECT count(*) FROM external_qc_disposition WHERE status='HOLD_CONFLICT_OR_ERROR') AS conflict_hold,
       (SELECT count(*) FROM external_qc_disposition WHERE status='AFFILIATION_NOT_INDEPENDENTLY_CONFIRMED') AS affiliation_unconfirmed,
       (SELECT count(*) FROM quality_control WHERE batch_id='pubmed_external_qc') AS new_evidence_rows,
       (SELECT count(DISTINCT paper_id) FROM quality_control WHERE batch_id!='pubmed_external_qc' AND status IN ('CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH','DOI_TITLE_EXPLICIT_AFFILIATION_MATCH')) AS legacy_cross_source_records,
       (SELECT count(*) FROM publications WHERE promotion=1) AS promoted;
    """)
def append(db,entries,grouped):
    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(BATCH,"Crossref/EuropePMC",AID,QC_SHA,len(entries),"EXTERNAL_QC_STAGING"))
    for e in entries:
        db.execute("INSERT INTO quality_control VALUES(?,?,?,?,?,?,?)",("PMID:"+e["pmid"],e["source"],e["status"],e["url"],e["checked_at"],BATCH,dump(e)))
    for p,es in grouped.items():
        status,holds=classify(es);by={e["source"]:e["status"] for e in es}
        db.execute("INSERT INTO external_qc_disposition VALUES(?,?,?,?,?,?,?)",("PMID:"+p,BATCH,status,by["Crossref"],by["EuropePMC"],dump(holds),int(status=="PUBLISHER_CROSSCHECK_PASS")))
    db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",(BATCH,"EXTERNAL_QC_INTEGRATION","Publisher and MED mirror separated; evidence appended; no publication promotion."))

def run(staging,qc,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"input.sqlite"
            with read_zip(staging,DB_SHA) as z:
                b=z.read("unified_staging.sqlite"); m=json.loads(z.read("report.json"))
                require(sha(b)==SQLITE_SHA==m["sqlite_sha256"] and m["status"]=="UNIFIED_STAGING_BUILT" and m["production_promoted"] is False and m["external_qc_integrated"] is False,"staging prerequisite")
                p.write_bytes(b)
            db=sqlite3.connect(p);db.row_factory=sqlite3.Row
            try:
                db.execute("PRAGMA foreign_keys=ON")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","input integrity")
                pubs={r["pmid"]:dict(r) for r in db.execute("SELECT pmid,doi,title FROM publications WHERE source='PubMed'")}
                require(len(pubs)==40 and db.execute("SELECT count(*) FROM publications").fetchone()[0]==60,"input population")
                with read_zip(qc,QC_SHA) as z: entries,grouped,summary=replay(z,pubs)
                unchanged=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT IN ('collection_status','quality_control','update_log') AND name NOT LIKE 'sqlite_%'")]
                preserved={t:snapshot(db,t) for t in unchanged}
                prior={t:[tuple(r) for r in db.execute("SELECT * FROM "+t+" ORDER BY rowid")] for t in ("collection_status","quality_control","update_log")}
                schema(db)
                with db:
                    append(db,entries,grouped)
                    require(preserved=={t:snapshot(db,t) for t in unchanged},"source rows changed")
                    for t,old in prior.items():
                        require([tuple(r) for r in db.execute("SELECT * FROM "+t+" WHERE batch_id IS NULL OR batch_id!=? ORDER BY rowid",(BATCH,))]==old,"prior evidence changed: "+t)
                    require(not db.execute("PRAGMA foreign_key_check").fetchall() and db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
                    d=dict(db.execute("SELECT * FROM external_qc_dashboard").fetchone())
                    require(d=={"staged_publications":60,"evaluated_pubmed":40,"publisher_crosscheck_pass":19,"conflict_hold":7,"affiliation_unconfirmed":14,"new_evidence_rows":80,"legacy_cross_source_records":5,"promoted":0},"dashboard mismatch")
                    legacy=[dict(r) for r in db.execute("SELECT paper_id,source,status FROM quality_control WHERE batch_id!=? AND status IN ('CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH','DOI_TITLE_EXPLICIT_AFFILIATION_MATCH') ORDER BY paper_id,source",(BATCH,))]
                    queue=[dict(r) for r in db.execute("SELECT paper_id,crossref_status,europepmc_status,hold_reasons_json FROM external_qc_disposition WHERE status='HOLD_CONFLICT_OR_ERROR' ORDER BY paper_id")]
            finally: db.close()
            final=out/"staging_qc.sqlite"
            with final.open("xb") as f: f.write(p.read_bytes())
            for name,records in (("conflict_queue.jsonl",queue),("legacy_verification_inventory.jsonl",legacy)):
                (out/name).write_text("".join(dump(r)+"\n" for r in records),encoding="utf8")
            report.update(status="EXTERNAL_QC_INTEGRATED_STAGING",dashboard=d,disposition_counts=summary,raw_response_replay=80,prior_rows_preserved=True,sqlite_sha256=sha(final.read_bytes()),scope="Publisher metadata crosscheck only; legacy independence not audited; MED mirror not independent; no fulltext or production promotion.")
    except Exception as exc: report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="EXTERNAL_QC_INTEGRATED_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("staging","qc","out"): p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.staging,a.qc,a.out) else 1)
