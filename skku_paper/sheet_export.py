"""Deterministic, read-only export for the three empty Sheets tabs."""
import argparse, hashlib, json, sqlite3
from pathlib import Path

QUERIES = {
    "Researchers": """SELECT r.author_id,r.display_name,r.orcid,r.identity_status,r.current_department,r.current_lab,
    CASE WHEN EXISTS(SELECT 1 FROM authorships a JOIN authorship_affiliations af USING(paper_id,ordinal)
    WHERE a.author_id=r.author_id AND af.institution_id='https://openalex.org/I848706') THEN 1 ELSE 0 END
    FROM researchers r ORDER BY r.author_id""",
    "Affiliations": "SELECT institution_id,name,ror,country,relationship_status FROM affiliations ORDER BY institution_id",
    "Authorships": """SELECT a.paper_id,a.ordinal,a.author_id,a.raw_name,a.position,a.corresponding,a.co_first,a.published_affiliation_json,
    (SELECT json_group_array(institution_id) FROM (SELECT institution_id FROM authorship_affiliations af
    WHERE af.paper_id=a.paper_id AND af.ordinal=a.ordinal ORDER BY institution_id))
    FROM authorships a ORDER BY a.paper_id,a.ordinal"""
}
HEADERS={
    "Researchers":["author_id","display_name","orcid","identity_status","current_department","current_lab","skku_direct_link"],
    "Affiliations":["institution_id","name","ror","country","relationship_status"],
    "Authorships":["paper_id","ordinal","author_id","raw_name","position","corresponding","co_first","published_affiliation_json","institution_ids"]
}
def export(db_path, out):
    db_path=Path(db_path).resolve()
    out=Path(out)
    if out.exists(): raise FileExistsError(out)
    with sqlite3.connect(db_path.as_uri()+"?mode=ro",uri=True) as db:
        if db.execute("PRAGMA integrity_check").fetchone()!=("ok",): raise ValueError("integrity check")
        if db.execute("PRAGMA foreign_key_check").fetchone(): raise ValueError("foreign keys")
        if db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0]: raise ValueError("not staging")
        result={}
        for tab,query in QUERIES.items():
            rows=db.execute(query).fetchall()
            if len(rows)>999: raise ValueError("Sheet grid limit; use bounded summary")
            if any(len(str(v))>49000 for row in rows for v in row if v is not None): raise ValueError("cell too large")
            result[tab]={"header":HEADERS[tab],"rows":rows,"count":len(rows)}
    out.mkdir(parents=True)
    for tab, payload in result.items():
        data=json.dumps(payload,ensure_ascii=False,separators=(",",":")).encode()
        (out/(tab+".json")).write_bytes(data)
    manifest={tab:{"rows":p["count"],"sha256":hashlib.sha256((out/(tab+".json")).read_bytes()).hexdigest()} for tab,p in result.items()}
    (out/"manifest.json").write_text(json.dumps(manifest,sort_keys=True),encoding="utf8")
    print(json.dumps(manifest,sort_keys=True))
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--db",required=True)
    p.add_argument("--out",required=True)
    a=p.parse_args()
    export(a.db,a.out)
