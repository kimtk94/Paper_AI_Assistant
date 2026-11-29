"""Replay 500-record checkpoint and extend a copy of the QC staging catalog."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
import zipfile
from audit_pubmed_readback import read_zip,require
from pubmed_backfill import inputs,plan_ids,audit,summarize,dump,STAGING_SHA,SQLITE_SHA
from build_unified_staging import snapshot,counts

ARTIFACT=15324051603
ARCHIVE_SHA="cd82f975ac52d93a12aff18eaf6a9eec238023d27dbd1a9056747c0d7b4b4eab"
JSONL_SHA="35b9a7ec67dcc95be47740ddb65f224a509e9d3ed0b4fe32f7ccd1aca973c13d"
BATCH="pubmed_backfill_500"
def sha(b): return hashlib.sha256(b).hexdigest()

def load_backfill(path,rows,excluded,old_dois,tmp):
    require(sha(Path(path).read_bytes())==ARCHIVE_SHA,"backfill archive SHA mismatch")
    with zipfile.ZipFile(path) as z:
        require(len(z.namelist())==len(set(z.namelist())) and sum(x.file_size for x in z.infolist())<250_000_000 and z.testzip() is None,"archive manifest")
        require(set(z.namelist())=={"checkpoint.sqlite","publications.jsonl","report.json","phase1.json","phase2.json"},"archive files")
        m=json.loads(z.read("report.json")); first=json.loads(z.read("phase1.json")); second=json.loads(z.read("phase2.json"))
        raw=z.read("publications.jsonl")
        require(sha(raw)==JSONL_SHA==m["jsonl_sha256"]==second["jsonl_sha256"],"JSONL SHA mismatch")
        require(m["status"]=="BACKFILL_COMPLETE_STAGING" and m["committed"]==500 and m["api_batches"]==0 and not m["production_promoted"] and not m["external_verification"],"report state")
        require(first["committed"]==250 and first["api_batches"]==10 and second["previously_committed"]==250 and second["committed"]==500 and second["api_batches"]==10,"resume state")
        p=Path(tmp)/"checkpoint.sqlite";p.write_bytes(z.read("checkpoint.sqlite"))
    db=sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True)
    try:
        plan=plan_ids(rows,excluded)
        require([x[0] for x in db.execute("SELECT pmid FROM plan ORDER BY ordinal")]==plan,"plan mismatch")
        scope=json.loads(db.execute("SELECT value FROM metadata WHERE key='scope'").fetchone()[0])
        require(scope==m["scope"]==first["scope"]==second["scope"] and scope["plan_sha"]==sha(dump(plan).encode()),"scope mismatch")
        require(audit(db,plan,rows)==500 and db.execute("SELECT count(*) FROM batches").fetchone()[0]==20,"checkpoint coverage")
        replay=summarize(db,old_dois)
        require("".join(dump(r)+"\n" for r in replay).encode()==raw,"replay JSONL mismatch")
    finally: db.close()
    return replay

def insert(db,r,batch_id=BATCH,artifact_id=ARTIFACT):
    require(r["backfill_status"]=="STAGED_SOURCE_METADATA" and r["record_status"]=="METADATA_ONLY" and not r["production_promoted"] and not r["independently_verified"],"unsafe record")
    p="PMID:"+r["pmid"]
    pmcids={x["value"] for x in r["identifiers"] if x["type"]=="pmc" and x["value"]}
    require(len(pmcids)<=1,"conflicting PMCID")
    abstract="\n".join((x["label"]+": " if x["label"] else "")+(x["text"] or "") for x in r["abstract_sections"]) or None
    db.execute("""INSERT INTO publications(paper_id,doi,pmid,pmcid,title,journal,work_type,abstract,affiliation_status,review_status,source,batch_id,raw_json,promotion)
        VALUES(?,?,?,?,?,?,?,?,?,'METADATA_ONLY','PubMed',?,?,0)""",(p,r["doi"],r["pmid"],next(iter(pmcids),None),r["title"],r["journal"],dump(r["publication_types"]),abstract,r["affiliation_status"],batch_id,dump(r)))
    db.execute("INSERT INTO pubmed_source_details VALUES(?,?,?,?,?,?,?,?,?,?)",(p,r["pmid"],r["canonical_year"],r["canonical_year_basis"],dump(r["publication_dates"]),dump(r["search_years"]),r["doi_status"],r["affiliation_status"],artifact_id,sha(dump(r).encode())))
    for i,a in enumerate(r["authors"],1):
        require(i==a["position"],"author ordinal")
        name=a["collective_name"] or " ".join(x for x in (a["fore_name"],a["last_name"]) if x) or None
        db.execute("INSERT INTO authorships VALUES(?,?,?,?,?,?,?,?,?)",(p,i,None,name,None,None,None,dump(a["affiliations"]),dump(a)))
        db.execute("INSERT INTO pubmed_author_evidence VALUES(?,?,?,?)",(p,i,dump(a["identifiers"]),int(a["skku_explicit_phrase"])))
    db.execute("INSERT INTO quality_control VALUES(?,?,?,?,?,?,?)",(p,"PubMed_checkpoint_replay","SOURCE_REPLAY_VERIFIED",None,None,batch_id,dump({"pmid":r["pmid"],"artifact_id":artifact_id,"independent_external":False})))

def disposition(db,r):
    if r["backfill_status"]=="STAGED_SOURCE_METADATA": insert(db,r)
    else: db.execute("INSERT INTO backfill_hold VALUES(?,?,?,?,?)",(r["pmid"],r["backfill_status"],BATCH,sha(dump(r).encode()),dump(r)))

def run(membership,staging,backfill,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False}
    try:
        rows,excluded,old_dois=inputs(membership,staging)
        with tempfile.TemporaryDirectory() as tmp:
            records=load_backfill(backfill,rows,excluded,old_dois,tmp)
            p=Path(tmp)/"staging.sqlite"
            with read_zip(staging,STAGING_SHA) as z:
                b=z.read("staging_qc.sqlite");require(sha(b)==SQLITE_SHA,"staging SHA");p.write_bytes(b)
            db=sqlite3.connect(p);db.row_factory=sqlite3.Row
            try:
                db.execute("PRAGMA foreign_keys=ON")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","input integrity")
                before=counts(db)
                require(before=={"publications":60,"authorships":726,"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"input counts")
                old_ids=[x[0] for x in db.execute("SELECT paper_id FROM publications")]
                changed=("publications","authorships","pubmed_source_details","pubmed_author_evidence","quality_control","collection_status","update_log")
                unchanged=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'") if r[0] not in changed]
                prior={t:snapshot(db,t) for t in unchanged}
                prior_rows={t:[tuple(r) for r in db.execute("SELECT * FROM "+t+" ORDER BY rowid")] for t in changed}
                db.executescript("""CREATE TABLE backfill_hold(pmid TEXT PRIMARY KEY,status TEXT NOT NULL,batch_id TEXT NOT NULL REFERENCES collection_status(batch_id),record_sha256 TEXT NOT NULL,raw_json TEXT NOT NULL);""")
                with db:
                    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(BATCH,"PubMed",ARTIFACT,ARCHIVE_SHA,len(records),"BACKFILL_REPLAY_STAGING"))
                    for r in records: disposition(db,r)
                    db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",(BATCH,"BACKFILL_INTEGRATION","500 replayed, source-qualified records staged, holds separated"))
                    require(prior=={t:snapshot(db,t) for t in unchanged},"prior relations changed")
                    for t in changed:
                        if t in ("collection_status","update_log","quality_control"):
                            query="SELECT * FROM "+t+" WHERE batch_id IS NULL OR batch_id!=? ORDER BY rowid";args=[BATCH]
                        else:
                            query="SELECT * FROM "+t+" WHERE paper_id IN ("+",".join("?" for _ in old_ids)+") ORDER BY rowid";args=old_ids
                        require([tuple(r) for r in db.execute(query,args)]==prior_rows[t],"prior rows changed: "+t)
                    after=counts(db)
                    eligible=[r for r in records if r["backfill_status"]=="STAGED_SOURCE_METADATA"]
                    held=[r for r in records if r["backfill_status"]!="STAGED_SOURCE_METADATA"]
                    require(len(eligible)==499 and len(held)==1,"disposition totals")
                    require(after["publications"]==559 and after["authorships"]==726+sum(len(r["authors"]) for r in eligible) and after["researcher_source_ids"]==267 and not after["promoted"] and not after["fulltext_reviewed"],"output counts")
                    require(db.execute("SELECT count(*) FROM backfill_hold").fetchone()[0]==1 and db.execute("SELECT count(*) FROM external_qc_disposition").fetchone()[0]==40,"hold/QC counts")
                    require(not db.execute("PRAGMA foreign_key_check").fetchall() and db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
            finally: db.close()
            final=out/"expanded_staging.sqlite"
            with final.open("xb") as f:f.write(p.read_bytes())
            (out/"backfill_hold.jsonl").write_text("".join(dump(r)+"\n" for r in held),encoding="utf8")
            report.update(status="BACKFILL_INTEGRATED_STAGING",before=before,after=after,replayed=500,staged_new=499,held_new=1,raw_batches_replayed=20,prior_rows_preserved=True,sqlite_sha256=sha(final.read_bytes()),scope="Source metadata only; no independent external verification, identity merge or production promotion.")
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="BACKFILL_INTEGRATED_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("membership","staging","backfill","out"):p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.membership,a.staging,a.backfill,a.out) else 1)
