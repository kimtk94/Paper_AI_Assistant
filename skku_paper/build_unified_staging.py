"""Build a disposable unified staging catalog from immutable, audited inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
from audit_pubmed_readback import read_zip,audit_pilot,compare,require,norm_doi,norm_pmid,PILOT_SHA,CATALOG_SHA

AUDIT_SHA="f0ad6b584744cff4ee455897b8233db348454e71f2a399d6bb7a499235cc3705"
def dump(v): return json.dumps(v,ensure_ascii=False,sort_keys=True)
def sha(b): return hashlib.sha256(b).hexdigest()
def rows(db):
    return [dict(r) for r in db.execute("SELECT paper_id,doi,pmid,title,promotion FROM publications ORDER BY paper_id")]
def snapshot(db,table):
    # Stable typed content snapshot, independent of SQLite page layout.
    return sha(dump(sorted(dump(list(r)) for r in db.execute("SELECT * FROM "+table))).encode())
def counts(db):
    return {"publications":db.execute("SELECT count(*) FROM publications").fetchone()[0],
        "authorships":db.execute("SELECT count(*) FROM authorships").fetchone()[0],
        "researcher_source_ids":db.execute("SELECT count(*) FROM researchers").fetchone()[0],
        "promoted":db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0],
        "fulltext_reviewed":db.execute("SELECT count(*) FROM publications WHERE review_status NOT IN ('METADATA_ONLY','ABSTRACT_REVIEWED')").fetchone()[0]}
def add_schema(db):
    db.executescript("""
    CREATE TABLE pubmed_source_details(
        paper_id TEXT PRIMARY KEY REFERENCES publications(paper_id),
        pmid TEXT NOT NULL UNIQUE,
        canonical_year TEXT,
        canonical_year_basis TEXT NOT NULL,
        dates_json TEXT NOT NULL,
        search_years_json TEXT NOT NULL,
        doi_status TEXT NOT NULL,
        affiliation_status TEXT NOT NULL,
        source_artifact_id INTEGER NOT NULL,
        source_record_sha256 TEXT NOT NULL
    );
    CREATE TABLE pubmed_author_evidence(
        paper_id TEXT NOT NULL, ordinal INTEGER NOT NULL,
        identifiers_json TEXT NOT NULL, explicit_skku_phrase INTEGER NOT NULL CHECK(explicit_skku_phrase IN (0,1)),
        PRIMARY KEY(paper_id,ordinal),
        FOREIGN KEY(paper_id,ordinal) REFERENCES authorships(paper_id,ordinal)
    );
    CREATE VIEW unified_staging_dashboard AS
    SELECT (SELECT count(*) FROM publications) AS staged_publications,
        (SELECT count(*) FROM pubmed_source_details) AS pubmed_records,
        (SELECT count(*) FROM publications WHERE source='OpenAlex') AS openalex_source_records,
        (SELECT count(*) FROM pubmed_source_details WHERE affiliation_status='EXPLICIT_SKKU_PHRASE') AS pubmed_explicit_affiliation_records,
        (SELECT count(*) FROM pubmed_author_evidence) AS pubmed_author_rows,
        (SELECT count(*) FROM researchers) AS researcher_source_ids,
        (SELECT count(*) FROM publications WHERE promotion=1) AS promoted,
        (SELECT count(*) FROM publications WHERE review_status NOT IN ('METADATA_ONLY','ABSTRACT_REVIEWED')) AS fulltext_reviewed;
    """)
def insert_record(db,r):
    require(r["record_status"]=="METADATA_ONLY" and r["independently_verified"] is False and r["production_promoted"] is False,"invalid source state")
    p="PMID:"+r["pmid"]
    require(norm_pmid(r["pmid"])==r["pmid"] and norm_doi(r["doi"])==r["doi"],"invalid identifier")
    require(r["doi_status"]=="VALID_SINGLE","DOI unresolved")
    pmcids={x["value"] for x in r["identifiers"] if x["type"]=="pmc" and x["value"]}
    require(len(pmcids)<=1,"conflicting PMCID")
    # A canonical analytical year is not a full publication date. Keep source dates separately.
    abstract="\n".join((str(x["label"])+": " if x["label"] else "")+(x["text"] or "") for x in r["abstract_sections"]) or None
    db.execute("""INSERT INTO publications(paper_id,doi,pmid,pmcid,title,journal,work_type,abstract,affiliation_status,review_status,source,batch_id,raw_json,promotion)
        VALUES(?,?,?,?,?,?,?,?,?,'METADATA_ONLY','PubMed','pubmed_pilot',?,0)""",
        (p,r["doi"],r["pmid"],next(iter(pmcids),None),r["title"],r["journal"],dump(r["publication_types"]),abstract,r["affiliation_status"],dump(r)))
    db.execute("INSERT INTO pubmed_source_details VALUES(?,?,?,?,?,?,?,?,?,?)",(p,r["pmid"],r["canonical_year"],r["canonical_year_basis"],dump(r["publication_dates"]),dump(r["search_years"]),r["doi_status"],r["affiliation_status"],15323316934,sha(dump(r).encode())))
    for i,a in enumerate(r["authors"],1):
        require(i==a["position"],"ordinal mismatch")
        name=a["collective_name"] or " ".join(v for v in (a["fore_name"],a["last_name"]) if v) or None
        # No invented global author ID or name-based merge, no inferred corresponding/co-first authors.
        db.execute("INSERT INTO authorships VALUES(?,?,?,?,?,?,?,?,?)",(p,i,None,name,None,None,None,dump(a["affiliations"]),dump(a)))
        db.execute("INSERT INTO pubmed_author_evidence VALUES(?,?,?,?)",(p,i,dump(a["identifiers"]),int(a["skku_explicit_phrase"])))
    db.execute("INSERT INTO quality_control VALUES(?,?,?,?,?,?,?)",(p,"PubMed_XML_readback","SOURCE_READBACK_VERIFIED",None,None,"pubmed_pilot",dump({"pmid":r["pmid"],"audit_artifact_id":15323193246,"independent_external":False})))
def build(pilot,catalog,audit,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_qc_integrated":False}
    try:
        with read_zip(pilot,PILOT_SHA) as z: pubs=audit_pilot(z)
        with read_zip(audit,AUDIT_SHA) as z:
            ar=json.loads(z.read("report.json"))
            c=z.read("identifier_comparison.jsonl")
            require(ar["status"]=="READBACK_AND_LOCAL_JOIN_COMPLETE" and ar["production_promoted"] is False and sha(c)==ar["comparison_sha256"],"audit prerequisite")
            expected=[json.loads(l) for l in c.splitlines()]
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"source.sqlite"
            with read_zip(catalog,CATALOG_SHA) as z: p.write_bytes(z.read("catalog.sqlite"))
            db=sqlite3.connect(p)
            db.row_factory=sqlite3.Row
            try:
                db.execute("PRAGMA foreign_keys=ON")
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","input integrity")
                old=rows(db); before=counts(db)
                require(before=={"publications":20,"authorships":295,"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"old count mismatch")
                actual=compare(pubs,old)
                require(actual==expected and len(actual)==40 and all(x["status"]=="NO_IDENTIFIER_MATCH_IN_20" for x in actual),"identifier audit mismatch")
                unchanged=("researchers","affiliations","authorship_affiliations","collaboration","research_topics","study_design","methods","datasets","research_gap","research_ideas","my_research","paper_evaluation","publication_relations")
                preserved={t:snapshot(db,t) for t in unchanged}
                prior_pub=[tuple(x) for x in db.execute("SELECT * FROM publications ORDER BY paper_id")]
                prior_auth=[tuple(x) for x in db.execute("SELECT * FROM authorships ORDER BY paper_id,ordinal")]
                prior_qc=[tuple(x) for x in db.execute("SELECT * FROM quality_control ORDER BY paper_id,source,batch_id")]
                add_schema(db)
                with db:
                    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",("pubmed_pilot","PubMed",15323316934,PILOT_SHA,len(pubs),"READBACK_VERIFIED_STAGING"))
                    for r in pubs: insert_record(db,r)
                    db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",("pubmed_pilot","UNIFIED_STAGING","Immutable sources; no production promotion or external QC integration"))
                    require(preserved=={t:snapshot(db,t) for t in unchanged},"existing relations changed")
                    for table,previous,order in (("publications",prior_pub,"paper_id"),("authorships",prior_auth,"paper_id,ordinal"),("quality_control",prior_qc,"paper_id,source,batch_id")):
                        current=[tuple(x) for x in db.execute("SELECT * FROM "+table+" WHERE paper_id NOT LIKE 'PMID:%' ORDER BY "+order)]
                        require(current==previous,"existing "+table+" changed")
                    require(not db.execute("PRAGMA foreign_key_check").fetchall(),"foreign keys")
                    require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
                    after=counts(db)
                    require(after=={"publications":60,"authorships":726,"researcher_source_ids":267,"promoted":0,"fulltext_reviewed":0},"final count mismatch")
                    d=dict(db.execute("SELECT * FROM unified_staging_dashboard").fetchone())
                    require(d["pubmed_records"]==40 and d["pubmed_author_rows"]==431,"source detail count")
            finally: db.close()
            final=out/"unified_staging.sqlite"
            with final.open("xb") as f: f.write(p.read_bytes())
            report.update(status="UNIFIED_STAGING_BUILT",before=before,after=after,dashboard=d,existing_rows_preserved=True,sqlite_sha256=sha(final.read_bytes()),scope="Local identifier-distinct staging; no external QC, global author identity, production or Drive sync.")
    except Exception as exc: report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="UNIFIED_STAGING_BUILT"
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("pilot","catalog","audit","out"): p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if build(a.pilot,a.catalog,a.audit,a.out) else 1)
