"""Non-destructive complete PubMed staging ledger, built only from pinned archives."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile
import pubmed_incremental as p
from integrate_pubmed_expansion import replay as replay_10k
from publication_date_qc import normalize, snapshot
from audit_pubmed_readback import require, norm_pmid, norm_doi

AUDIT_ID=15349609522
AUDIT_SHA="01d93233319f12263887999ada35a23b694873c42e4719b6a5333f905bf10189"

def schema(db):
    db.executescript("""
    CREATE TABLE population_batches(artifact_id INTEGER PRIMARY KEY, archive_sha TEXT NOT NULL, scope TEXT NOT NULL, record_count INTEGER NOT NULL);
    CREATE TABLE pubmed_population_records(
      pmid TEXT PRIMARY KEY, doi TEXT, title TEXT, journal TEXT,
      source_status TEXT NOT NULL, date_status TEXT NOT NULL, date_basis TEXT NOT NULL,
      selected_date_json TEXT NOT NULL, author_count INTEGER,
      artifact_id INTEGER NOT NULL REFERENCES population_batches(artifact_id),
      raw_json TEXT NOT NULL, record_sha256 TEXT NOT NULL, baseline_paper_id TEXT REFERENCES publications(paper_id),
      CHECK(author_count IS NULL OR author_count>=0));
    CREATE INDEX population_doi_idx ON pubmed_population_records(doi);
    CREATE TABLE population_catalog_links(pmid TEXT NOT NULL REFERENCES pubmed_population_records(pmid),
      paper_id TEXT NOT NULL REFERENCES publications(paper_id), match_type TEXT NOT NULL,
      PRIMARY KEY(pmid,paper_id,match_type));
    CREATE VIEW population_doi_collisions AS SELECT doi,count(*) AS pmid_count FROM pubmed_population_records WHERE doi IS NOT NULL GROUP BY doi HAVING count(*)>1;
    CREATE VIEW population_review AS SELECT r.*,
      CASE WHEN source_status!='STAGED_SOURCE_METADATA' THEN 'HOLD_SOURCE'
           WHEN date_status NOT LIKE 'IN_SCOPE%' THEN 'HOLD_DATE'
           WHEN doi IS NULL THEN 'HOLD_DOI'
           WHEN EXISTS(SELECT 1 FROM population_doi_collisions c WHERE c.doi=r.doi) THEN 'HOLD_DUPLICATE_DOI'
           WHEN EXISTS(SELECT 1 FROM population_catalog_links l JOIN publications b USING(paper_id) WHERE l.pmid=r.pmid AND b.source!='PubMed') THEN 'HOLD_CATALOG_ALIAS'
           ELSE 'STAGED_SOURCE_DATE_QC' END AS disposition
      FROM pubmed_population_records r;
    """)

def add(db, raw, artifact_id, source_status=None, baseline_paper_id=None, dates=None):
    r=json.loads(raw)
    pmid=norm_pmid(r.get("pmid"))
    require(pmid is not None,"invalid PMID")
    status=source_status or r.get("backfill_status") or "NOT_VERIFIED"
    d=r.get("publication_dates") if dates is None else dates
    if r.get("record_status")=="METADATA_ONLY" and isinstance(d,list):
        _,_,chosen,basis,date_status=normalize(d)
    else:
        chosen=None; basis="UNKNOWN"; date_status="HOLD_UNSUPPORTED_OR_MISSING_DATES"
    authors=r.get("authors")
    db.execute("INSERT INTO pubmed_population_records VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)",
      (pmid,norm_doi(r.get("doi")),r.get("title"),r.get("journal"),status,date_status,basis,json.dumps(chosen),
       len(authors) if isinstance(authors,list) else None,artifact_id,raw,p.sha(raw.encode()),baseline_paper_id))

def append_records(db, records, artifact_id, digest, scope):
    db.execute("INSERT INTO population_batches VALUES(?,?,?,?)",(artifact_id,digest,scope,len(records)))
    for r in records: add(db,p.dump(r),artifact_id)

def links(db):
    for paper_id,pmid,doi in db.execute("SELECT paper_id,pmid,doi FROM publications"):
        pmid=norm_pmid(pmid); doi=norm_doi(doi)
        if pmid:
            db.execute("INSERT INTO population_catalog_links SELECT pmid,?,'PMID' FROM pubmed_population_records WHERE pmid=?",(paper_id,pmid))
        if doi:
            db.execute("INSERT INTO population_catalog_links SELECT pmid,?,'DOI' FROM pubmed_population_records WHERE doi=?",(paper_id,doi))

def build(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp); a=argparse.Namespace()
            for name,aid,digest in p.BASELINE:
                path=d/(name+".zip");p.download(repo,aid,digest,path);setattr(a,name,str(path))
            path=d/"audit.zip";p.download(repo,AUDIT_ID,AUDIT_SHA,path)
            with p.checked_zip(path,AUDIT_SHA) as z:
                audit=json.loads(z.read("final_audit.json"))
            require(audit["status"]=="PINNED_POPULATION_REPLAY_VERIFIED" and audit["cumulative_pubmed_fetched"]==p.POPULATION and audit["prior_overlap"]==0 and audit["production_promoted"] is False,"audit state")
            chain=p.validate_chain(audit["chain"][3:])
            require(chain==audit["chain"] and chain[-1]["target"]==p.POPULATION,"complete chain")
            rows,excluded,old_dois,fetched=p.base.inputs(a)
            a.expansion=a.final
            membership,records10=replay_10k(a,tmp)
            require(set(membership)==set(rows) and len(records10)==5000,"10k replay")
            catalog=d/"unified.sqlite"
            with p.checked_zip(a.catalog,p.BASELINE[3][2]) as z:
                blob=z.read("staging_5004.sqlite")
                require(p.sha(blob)==json.loads(z.read("report.json"))["sqlite_sha256"],"catalog member hash")
                catalog.write_bytes(blob)
            with sqlite3.connect(catalog) as db:
                db.execute("PRAGMA foreign_keys=ON")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","baseline integrity")
                tables=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
                before={t:snapshot(db,t) for t in tables}
                schema(db)
                # All original catalog tables remain unchanged. Baseline ledger points
                # to the sealed integrated catalog; original batch links remain in it.
                db.execute("INSERT INTO population_batches VALUES(?,?,?,?)",(p.BASELINE[3][1],p.BASELINE[3][2],"catalog_5000",5000))
                for pid,pmid,raw,dates in db.execute("SELECT p.paper_id,p.pmid,p.raw_json,d.dates_json FROM publications p JOIN pubmed_source_details d USING(paper_id) WHERE p.source='PubMed'"):
                    require(norm_pmid(json.loads(raw).get("pmid"))==norm_pmid(pmid),"baseline PMID")
                    add(db,raw,p.BASELINE[3][1],"STAGED_SOURCE_METADATA",pid,json.loads(dates))
                for pmid,status,raw in db.execute("SELECT pmid,status,raw_json FROM backfill_hold"):
                    require(norm_pmid(json.loads(raw).get("pmid"))==norm_pmid(pmid),"baseline hold PMID")
                    add(db,raw,p.BASELINE[3][1],status)
                require(db.execute("SELECT count(*) FROM pubmed_population_records").fetchone()[0]==5000,"baseline count")
                append_records(db,records10,p.BASELINE[4][1],p.BASELINE[4][2],"5000_to_10000")
                require({r[0] for r in db.execute("SELECT pmid FROM pubmed_population_records")}==fetched,"10k membership")
                for entry in chain:
                    path=d/"increment.zip";p.download(repo,entry["artifact_id"],entry["sha256"],path)
                    rec,_,done=p.replay(path,entry["sha256"],rows,excluded,old_dois,fetched,entry["target"])
                    append_records(db,rec,entry["artifact_id"],entry["sha256"],str(entry["target"]))
                    ids={x["pmid"] for x in rec}; fetched|=ids; excluded|=ids
                    old_dois|={norm_doi(x.get("doi")) for x in rec if norm_doi(x.get("doi"))}
                    require(len(fetched)==entry["target"] and done==len(rec),"replay count")
                    path.unlink()
                require(fetched==set(rows)=={r[0] for r in db.execute("SELECT pmid FROM pubmed_population_records")},"complete membership")
                links(db)
                require(before=={t:snapshot(db,t) for t in tables},"original catalog changed")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok" and not db.execute("PRAGMA foreign_key_check").fetchall(),"output integrity")
                require(db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0]==0,"promotion")
                require(all(p.sha(raw.encode())==digest for raw,digest in db.execute("SELECT raw_json,record_sha256 FROM pubmed_population_records")),"record hash")
                disposition=dict(db.execute("SELECT disposition,count(*) FROM population_review GROUP BY disposition"))
                require(sum(disposition.values())==p.POPULATION,"disposition coverage")
                report.update(status="UNIFIED_POPULATION_STAGING_VERIFIED",population=p.POPULATION,
                    distinct_pmids=len(fetched),original_tables_preserved=len(tables),
                    disposition=disposition,source_status=dict(db.execute("SELECT source_status,count(*) FROM pubmed_population_records GROUP BY source_status")),
                    date_status=dict(db.execute("SELECT date_status,count(*) FROM pubmed_population_records GROUP BY date_status")),
                    doi_groups=db.execute("SELECT count(*) FROM population_doi_collisions").fetchone()[0],
                    doi_collision_records=db.execute("SELECT coalesce(sum(pmid_count),0) FROM population_doi_collisions").fetchone()[0],
                    catalog_links=db.execute("SELECT count(*) FROM population_catalog_links").fetchone()[0],
                    original_publications=db.execute("SELECT count(*) FROM publications").fetchone()[0],audit_artifact=AUDIT_ID,
                    raw_archives_backed_up=False)
            target=out/"unified_pubmed_26174.sqlite"
            catalog.replace(target)
            report["sqlite_sha256"]=p.file_sha(target)
    except Exception as exc:
        report["status"]="HOLD";report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="UNIFIED_POPULATION_STAGING_VERIFIED"

if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--repo",required=True);parser.add_argument("--out",required=True)
    args=parser.parse_args();raise SystemExit(0 if build(args.repo,args.out) else 1)
