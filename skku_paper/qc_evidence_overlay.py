"""Attach replayed external QC evidence to a disposable staging copy.
Original tables and all dispositions remain unchanged.
"""
import argparse,json,sqlite3,tempfile,shutil
from pathlib import Path
from collections import Counter
import pubmed_incremental as p
from qc_hold_pilot import ARTIFACT,ZIP_SHA,DB_SHA,selection,alias_candidate,decision
from qc_affiliation_remaining import remaining
from pubmed_external_qc import crossref
from publication_date_qc import snapshot
from audit_pubmed_readback import require
SPECS=[
 (15351567525,"4bd0bbc57b96ea542f58231b241df46164bd593c5c78861a4c21664a78e6343b",27),
 (15351409056,"de0b2da869b27b7fd25844b7e056a1e555cacc4ebb8eb414ecf912e8338c2644",36)]
def schema(db):
    db.executescript("""
    CREATE TABLE external_hold_evidence(
      pmid TEXT PRIMARY KEY REFERENCES pubmed_population_records(pmid),
      artifact_id INTEGER NOT NULL, archive_sha256 TEXT NOT NULL,
      record_sha256 TEXT NOT NULL, response_sha256 TEXT NOT NULL,
      external_status TEXT NOT NULL, explicit_affiliation_count INTEGER NOT NULL,
      decision TEXT NOT NULL, evidence_json TEXT NOT NULL, response_raw BLOB NOT NULL,
      applied INTEGER NOT NULL DEFAULT 0 CHECK(applied=0));
    CREATE VIEW hold_review_overlay AS
      SELECT r.pmid,r.doi,r.title,r.disposition AS original_disposition,
      e.external_status,e.decision,e.explicit_affiliation_count,
      CASE WHEN e.decision IN ('ALIAS_LINK_CANDIDATE','AFFILIATION_RECOVERY_CANDIDATE')
      THEN 'RECOVERY_CANDIDATE_NOT_APPLIED'
      WHEN e.pmid IS NOT NULL THEN 'EXTERNAL_CHECKED_HOLD'
      ELSE 'NOT_CHECKED' END AS overlay_status
      FROM population_review r LEFT JOIN external_hold_evidence e USING(pmid)
      WHERE r.disposition!='STAGED_SOURCE_DATE_QC';
    """)
def replay(db,z,aid,digest,expected,by_id,chosen):
    report=json.loads(z.read("report.json"))
    require(report["status"]=="QC_PILOT_EXECUTED" and report["checked"]==expected and report["production_promoted"] is False,"pilot state")
    entries=[json.loads(l) for l in z.read("evidence.jsonl").splitlines()]
    require(len(entries)==expected and {e["pmid"] for e in entries}==chosen,"evidence scope")
    for e in entries:
        r=by_id[e["pmid"]]
        require(e["record_sha256"]==r["record_sha256"] and e["doi"]==r["doi"] and e["date_status"]==r["date_status"] and e["source_status"]==r["source_status"],"record binding")
        raw=z.read(e["raw_file"])
        require(p.sha(raw)==e["raw_sha256"],"response hash")
        verdict,ev=("NOT_FOUND",[]) if e["http_status"]==404 else crossref(r,json.loads(raw))
        require(verdict==e["external_status"] and len(ev)==e["explicit_affiliation_count"],"publisher replay")
        links=[dict(x) for x in db.execute("SELECT p.paper_id,p.pmid,p.doi,p.title FROM population_catalog_links l JOIN publications p USING(paper_id) WHERE l.pmid=?",(r["pmid"],))]
        d=decision(r,verdict,alias_candidate(r,links))
        require(d==e["decision"],"decision replay")
        db.execute("INSERT INTO external_hold_evidence VALUES(?,?,?,?,?,?,?,?,?,?,0)",(e["pmid"],aid,digest,r["record_sha256"],e["raw_sha256"],verdict,len(ev),d,p.dump(e),raw))
    require(dict(Counter(e["decision"] for e in entries))==report["decisions"],"report disposition")
def build(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    result={"status":"HOLD","production_promoted":False,"resolved":0}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp);archive=d/"source.zip";p.download(repo,ARTIFACT,ZIP_SHA,archive)
            with p.checked_zip(archive,ZIP_SHA) as z:
                source=d/"source.sqlite"
                with z.open("unified_pubmed_26174.sqlite") as src,source.open("xb") as dst:shutil.copyfileobj(src,dst)
            require(p.file_sha(source)==DB_SHA,"source hash")
            target=d/"overlay.sqlite";shutil.copyfile(source,target)
            with sqlite3.connect(target) as db:
                db.row_factory=sqlite3.Row
                db.execute("PRAGMA foreign_keys=ON")
                tables=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
                db.row_factory=None
                before={t:snapshot(db,t) for t in tables}
                db.row_factory=sqlite3.Row
                rows=[dict(r) for r in db.execute("SELECT pmid,doi,title,source_status,date_status,disposition,record_sha256,raw_json FROM population_review WHERE disposition!='STAGED_SOURCE_DATE_QC'")]
                require(len(rows)==546 and all(p.sha(r["raw_json"].encode())==r["record_sha256"] for r in rows),"hold scope")
                by_id={r["pmid"]:r for r in rows};first={r["pmid"] for r in selection(rows)}
                second={r["pmid"] for r in remaining(rows,first)}
                require(len(first)==27 and len(second)==36 and not first&second,"selection coverage")
                schema(db)
                for (aid,digest,n),chosen in zip(SPECS,(first,second)):
                    path=d/"evidence.zip";p.download(repo,aid,digest,path)
                    with p.checked_zip(path,digest) as z:replay(db,z,aid,digest,n,by_id,chosen)
                    path.unlink()
                db.row_factory=None
                require(before=={t:snapshot(db,t) for t in tables},"original tables modified")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok" and not db.execute("PRAGMA foreign_key_check").fetchall(),"integrity")
                require(db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0]==0,"promotion")
                require(db.execute("SELECT count(*) FROM external_hold_evidence").fetchone()[0]==63,"evidence coverage")
                disp=dict(db.execute("SELECT overlay_status,count(*) FROM hold_review_overlay GROUP BY overlay_status"))
                require(disp=={"RECOVERY_CANDIDATE_NOT_APPLIED":3,"EXTERNAL_CHECKED_HOLD":60,"NOT_CHECKED":483},"overlay totals")
                require(db.execute("SELECT count(*) FROM population_review WHERE disposition='STAGED_SOURCE_DATE_QC'").fetchone()[0]==25628,"baseline QC")
                result.update(status="QC_EVIDENCE_OVERLAY_VERIFIED",checked=63,original_tables_preserved=len(tables),overlay=disp,baseline_qc_pass=25628,original_hold=546)
            require(p.file_sha(source)==DB_SHA,"source changed")
            dest=out/"unified_pubmed_qc_overlay.sqlite";target.replace(dest);result["sqlite_sha256"]=p.file_sha(dest)
    except Exception as exc:
        result["status"]="HOLD";result["error"]=type(exc).__name__+": "+str(exc)[:300]
    (out/"report.json").write_text(json.dumps(result,indent=2,sort_keys=True))
    print(json.dumps(result))
    return result["status"]=="QC_EVIDENCE_OVERLAY_VERIFIED"
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True)
    args=a.parse_args();raise SystemExit(0 if build(args.repo,args.out) else 1)
