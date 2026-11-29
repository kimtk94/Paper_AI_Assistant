"""Independent read-back gate for staging exports; never writes to Sheets."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path

TABS = {
    "Researchers": ("author_id display_name orcid identity_status current_department current_lab skku_direct_link", "researchers"),
    "Affiliations": ("institution_id name ror country relationship_status", "affiliations"),
    "Authorships": ("paper_id ordinal author_id raw_name position corresponding co_first published_affiliation_json institution_ids", "authorships"),
}
def require(condition, message):
    if not condition:
        raise ValueError(message)

def audit(db_path, export_dir):
    root = Path(export_dir)
    require({p.name for p in root.iterdir()} == {"manifest.json", *(t+".json" for t in TABS)}, "unexpected export files")
    manifest = json.loads((root/"manifest.json").read_bytes())
    require(set(manifest) == set(TABS), "manifest tabs")
    payloads = {}
    for tab, (columns, _) in TABS.items():
        raw = (root/(tab+".json")).read_bytes()
        payload = json.loads(raw)
        require(set(payload) == {"header","rows","count"}, "payload keys: "+tab)
        require(payload["header"] == columns.split(), "headers: "+tab)
        rows = payload["rows"]
        require(isinstance(rows,list) and all(isinstance(r,list) and len(r)==len(payload["header"]) for r in rows), "row width: "+tab)
        require(type(payload["count"]) is int and payload["count"] == len(rows), "row count: "+tab)
        require(manifest[tab] == {"rows":len(rows),"sha256":hashlib.sha256(raw).hexdigest()}, "manifest digest/count: "+tab)
        payloads[tab] = rows
    with sqlite3.connect(Path(db_path).resolve().as_uri()+"?mode=ro",uri=True) as db:
        require(db.execute("PRAGMA integrity_check").fetchone()==("ok",), "db integrity")
        require(not db.execute("PRAGMA foreign_key_check").fetchall(), "db foreign keys")
        require(not db.execute("SELECT 1 FROM publications WHERE promotion != 0").fetchone(), "not staging")
        authors = {r[0]:list(r) for r in db.execute("SELECT author_id,display_name,orcid,identity_status,current_department,current_lab FROM researchers")}
        institutions = {r[0]:list(r) for r in db.execute("SELECT institution_id,name,ror,country,relationship_status FROM affiliations")}
        links = {}
        for paper,ordinal,inst in db.execute("SELECT paper_id,ordinal,institution_id FROM authorship_affiliations"):
            require(inst in institutions,"unknown linked institution")
            links.setdefault((paper,ordinal),[]).append(inst)
        skku = set()
        expected_authorships=[]
        for row in db.execute("SELECT paper_id,ordinal,author_id,raw_name,position,corresponding,co_first,published_affiliation_json FROM authorships ORDER BY paper_id,ordinal"):
            ids=sorted(links.get((row[0],row[1]),[]))
            if "https://openalex.org/I848706" in ids and row[2] is not None:
                skku.add(row[2])
            expected_authorships.append(list(row)+[ids])
        actual_authorships=[]
        for row in payloads["Authorships"]:
            ids=json.loads(row[-1])
            require(isinstance(ids,list) and all(isinstance(i,str) for i in ids), "invalid affiliation list")
            actual_authorships.append(row[:-1]+[ids])
        require(actual_authorships==expected_authorships,"authorship values or order")
        require(payloads["Affiliations"]==[institutions[k] for k in sorted(institutions)],"affiliation values or order")
        require(payloads["Researchers"]==[authors[k]+[int(k in skku)] for k in sorted(authors)],"researcher values or order")
    result={"status":"STAGING_EXPORT_READBACK_PASS","rows":{t:len(r) for t,r in payloads.items()},"skku_source_ids":len(skku),"manifest_sha256":hashlib.sha256((root/"manifest.json").read_bytes()).hexdigest(),"live_sheet_verified":False,"identity_verified":False,"promotion":False}
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--db",required=True)
    p.add_argument("--export",required=True)
    p.add_argument("--report",required=True)
    a=p.parse_args()
    result=audit(a.db,a.export)
    with open(a.report,"x",encoding="utf8") as f:
        json.dump(result,f,sort_keys=True)
    print(json.dumps(result,sort_keys=True))
