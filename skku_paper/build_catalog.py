"""Build a disposable catalog from exact immutable artifacts; never replace production."""
import argparse
import hashlib
import json
import sqlite3
import tempfile
import zipfile
from pathlib import Path
from pilot import doi_norm
from cursor_backfill import digest

SKKU="https://openalex.org/I848706"
EXPECTED={
 "pilot":(15317494714,"d61b7329502605003907a3a96706334e119802e11f05664cc5fb6523d7af5f13"),
 "fallback":(15319084604,"a0766bf6eb1674069df16e88d2cf6a849c72ba3c38f225f06fec78eb7a9f9818"),
 "cursor":(15319836964,"7e10d8a4e9364874763a133e00c12972a8c504895a0efc5a1d6219de4014d51c")
}
def dump(v): return json.dumps(v,ensure_ascii=False,sort_keys=True)
def rows(z,name): return [json.loads(l) for l in z.read(name).splitlines() if l.strip()]
def archive(path,key):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=EXPECTED[key][1]: raise ValueError("Artifact digest mismatch: "+key)
    z=zipfile.ZipFile(path)
    if z.testzip(): z.close(); raise ValueError("ZIP CRC failure")
    return z
def flag(v): return int(v) if isinstance(v,bool) else None
def batch(db,key,count,status):
    aid,sha=EXPECTED[key]
    db.execute("INSERT INTO collection_status VALUES(?,?,?,?,?,?)",(key,"OpenAlex/Crossref" if key=="pilot" else "EuropePMC/DataCite" if key=="fallback" else "OpenAlex",aid,sha,count,status))
def put_work(db,p,batch_id):
    pid=p["paper_id"]; doi=doi_norm(p.get("doi"))
    if p.get("doi") and not doi: raise ValueError("Malformed DOI")
    if p.get("review_status")!="METADATA_ONLY": raise ValueError("Unexpected review state")
    db.execute("""INSERT INTO publications(paper_id,doi,pmid,pmcid,title,publication_date,journal,work_type,keywords_json,citations,citation_checked_at,open_access_json,retracted,affiliation_status,review_status,source,checked_at,batch_id,raw_json)
       VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",(pid,doi,p.get("pmid"),p.get("pmcid"),p.get("title"),p.get("publication_date"),p.get("journal"),p.get("type"),dump(p.get("keywords")),p.get("cited_by_count"),p.get("retrieved_at"),dump(p.get("open_access")),flag(p.get("retracted")),p["affiliation_status"],"METADATA_ONLY",p["source"],p.get("retrieved_at"),batch_id,dump(p)))
    # Do not infer co-first authorship, current affiliation or identity from name.
    direct=False
    for ordinal,a in enumerate(p.get("authors") or [],1):
        author=a.get("author") or {}; aid=author.get("id")
        if aid:
            previous=db.execute("SELECT orcid FROM researchers WHERE author_id=?",(aid,)).fetchone()
            if previous and previous[0] and author.get("orcid") and previous[0]!=author["orcid"]:
                db.execute("UPDATE researchers SET identity_status='CONFLICT' WHERE author_id=?",(aid,))
                db.execute("INSERT INTO error_log(batch_id,error_type,detail) VALUES(?,?,?)",(batch_id,"AUTHOR_ORCID_CONFLICT",aid))
            db.execute("INSERT OR IGNORE INTO researchers(author_id,display_name,orcid) VALUES(?,?,?)",(aid,author.get("display_name"),author.get("orcid")))
        db.execute("INSERT INTO authorships VALUES(?,?,?,?,?,?,?,?,?)",(pid,ordinal,aid,a.get("raw_author_name"),a.get("author_position"),flag(a.get("is_corresponding")),None,dump(a.get("raw_affiliation_strings")),dump(a)))
        for i in a.get("institutions") or []:
            iid=i.get("id")
            if not iid: continue
            direct=direct or iid==SKKU
            db.execute("INSERT OR IGNORE INTO affiliations VALUES(?,?,?,?,?)",(iid,i.get("display_name"),i.get("ror"),i.get("country_code"),"SKKU_DIRECT_ID" if iid==SKKU else "NOT_VERIFIED"))
            db.execute("INSERT OR IGNORE INTO authorship_affiliations VALUES(?,?,?)",(pid,ordinal,iid))
            db.execute("INSERT OR IGNORE INTO collaboration VALUES(?,?,?)",(pid,iid,"DIRECT_SKKU" if iid==SKKU else "COAUTHOR_INSTITUTION"))
    if direct!=(p["affiliation_status"]=="OPENALEX_DIRECT_MATCH"): raise ValueError("Direct affiliation status inconsistent")
    for t in p.get("topics") or []:
        if t.get("id"): db.execute("INSERT OR IGNORE INTO research_topics VALUES(?,?,?,?,?)",(pid,t["id"],t.get("display_name"),t.get("score"),"OpenAlex"))
def put_qc(db,row,batch_id,source):
    found=db.execute("SELECT doi FROM publications WHERE paper_id=?",(row["paper_id"],)).fetchone()
    if not found or doi_norm(row.get("doi"))!=found[0]: raise ValueError("QC identity mismatch")
    db.execute("INSERT INTO quality_control VALUES(?,?,?,?,?,?,?)",(row["paper_id"],source,row["status"],row.get("source_url"),row.get("checked_at"),batch_id,dump(row)))
def build(pilot,fallback,cursor,out):
    if out.exists(): raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    with archive(pilot,"pilot") as pz,archive(fallback,"fallback") as fz,archive(cursor,"cursor") as cz,tempfile.TemporaryDirectory() as temp:
        p=rows(pz,"publications.jsonl"); q=rows(pz,"crossref/independent_qc.jsonl"); f=rows(fz,"fallback_qc.jsonl")
        if len(p)!=10 or {x["paper_id"] for x in p}!={x["paper_id"] for x in q} or len(q)!=10: raise ValueError("Pilot manifest mismatch")
        file=Path(temp)/"source.sqlite";file.write_bytes(cz.read("staging.sqlite"))
        with sqlite3.connect(file) as src:
            if src.execute("PRAGMA integrity_check").fetchone()[0]!="ok": raise ValueError("Source SQLite corrupted")
            c=[json.loads(x[0]) for x in src.execute("SELECT payload FROM publications ORDER BY paper_id")]
            raw_ids=set()
            for raw,sha in src.execute("SELECT raw,sha256 FROM pages"):
                page=json.loads(raw)
                if digest(page)!=sha: raise ValueError("Source page hash mismatch")
                raw_ids.update(w["id"] for w in page["results"])
            if raw_ids!={x["paper_id"] for x in c} or len(c)!=10: raise ValueError("Cursor manifest mismatch")
        raw_p=json.loads(pz.read("raw_openalex.json"))["results"]
        if {x["id"] for x in raw_p}!={x["paper_id"] for x in p}: raise ValueError("Pilot raw manifest mismatch")
        unresolved={x["paper_id"] for x in q if x["status"]!="CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH"}
        if {x["paper_id"] for x in f}!=unresolved: raise ValueError("Fallback coverage mismatch")
        target=Path(temp)/"catalog.sqlite"
        db=sqlite3.connect(target)
        try:
            db.executescript(Path(__file__).with_name("catalog_schema.sql").read_text(encoding="utf-8"))
            with db:
                batch(db,"pilot",len(p),"PILOT_COMPLETE");batch(db,"fallback",len(f),"QC_COMPLETE");batch(db,"cursor",len(c),"PARTIAL_BLOCKED_AUTH")
                for x in p: put_work(db,x,"pilot")
                for x in c: put_work(db,x,"cursor")
                for x in q: put_qc(db,x,"pilot","Crossref")
                for x in f: put_qc(db,x,"fallback",x["source"])
                db.execute("INSERT INTO error_log(batch_id,error_type,detail) VALUES(?,?,?)",("cursor","BLOCKED_AUTH","Second page not collected; source checkpoint retained"))
                db.execute("INSERT INTO update_log(batch_id,action,detail) VALUES(?,?,?)",("pilot","CATALOG_BUILD","Three immutable inputs; staging only"))
                if db.execute("PRAGMA foreign_key_check").fetchall(): raise ValueError("Foreign key violation")
                if db.execute("PRAGMA integrity_check").fetchone()[0]!="ok": raise ValueError("Catalog integrity failure")
                cur=db.execute("SELECT * FROM dashboard")
                result=dict(zip([x[0] for x in cur.description],cur.fetchone()))
                if result["collected"]!=20 or result["cross_source_verified"]!=5 or result["promoted"] or result["fulltext_reviewed"]: raise ValueError("Unexpected catalog totals")
                result["researcher_source_ids"]=db.execute("SELECT count(*) FROM researchers").fetchone()[0]
                result["authorships"]=db.execute("SELECT count(*) FROM authorships").fetchone()[0]
                result["qc_evidence_rows"]=db.execute("SELECT count(*) FROM quality_control").fetchone()[0]
        finally: db.close()
        with out.open("xb") as dest: dest.write(target.read_bytes())
        print(dump(result))
        return result
if __name__=="__main__":
    a=argparse.ArgumentParser()
    for n in ("pilot","fallback","cursor","out"): a.add_argument("--"+n,type=Path,required=True)
    args=a.parse_args();build(args.pilot,args.fallback,args.cursor,args.out)
