"""Bounded OpenAlex backfill. SQLite is a staging checkpoint, not a promoted catalog."""
import argparse
import datetime as dt
import hashlib
import json
import sqlite3
from pathlib import Path
from pilot import get, normalize, ID

BASE="https://api.openalex.org/works"
def canonical(obj):
    return json.dumps(obj,ensure_ascii=False,sort_keys=True,separators=(",",":"))
def digest(obj):
    return hashlib.sha256(canonical(obj).encode("utf-8")).hexdigest()
def connect(path, start, end, size):
    if not 1 <= size <= 100 or not dt.date(2020,1,1) <= dt.date.fromisoformat(start) <= dt.date.fromisoformat(end):
        raise ValueError("Invalid scope")
    config={"institution":ID,"start":start,"end":end,"page_size":size,"sort":"publication_date:asc","schema":2}
    db=sqlite3.connect(path,timeout=30)
    db.execute("PRAGMA synchronous=FULL")
    db.executescript("""
    CREATE TABLE IF NOT EXISTS state(singleton INTEGER PRIMARY KEY CHECK(singleton=1), config TEXT NOT NULL, cursor TEXT, done INTEGER NOT NULL, pages INTEGER NOT NULL, initial_count INTEGER);
    CREATE TABLE IF NOT EXISTS pages(page INTEGER PRIMARY KEY, input_cursor TEXT UNIQUE NOT NULL, next_cursor TEXT, sha256 TEXT NOT NULL, raw TEXT NOT NULL, retrieved_at TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS publications(paper_id TEXT PRIMARY KEY, doi TEXT UNIQUE, payload TEXT NOT NULL, first_page INTEGER NOT NULL);
    """)
    with db:
        db.execute("INSERT OR IGNORE INTO state VALUES(1,?,'*',0,0,NULL)",(canonical(config),))
    if db.execute("SELECT config FROM state").fetchone()[0]!=canonical(config):
        db.close()
        raise ValueError("Checkpoint scope mismatch")
    return db,config

def commit_page(db, config, expected_cursor, response):
    rows=response["results"]
    meta=response["meta"]
    next_cursor=meta.get("next_cursor")
    if not isinstance(rows,list) or len(rows)>config["page_size"]: raise ValueError("Invalid page")
    if not isinstance(meta.get("count"),int) or meta["count"]<0: raise ValueError("Invalid population")
    if rows and (not next_cursor or next_cursor==expected_cursor):
        # A populated terminal page may have null next_cursor; a repeating cursor is invalid.
        if next_cursor==expected_cursor: raise ValueError("Cursor loop")
    normalized=[normalize(w) for w in rows]
    for w,p in zip(rows,normalized):
        if not p["paper_id"] or not p["publication_date"] or not config["start"]<=p["publication_date"]<=config["end"]:
            raise ValueError("Invalid work ID or date evidence")
        if p["affiliation_status"]!="OPENALEX_DIRECT_MATCH":
            if w.get("is_authors_truncated") is True:
                p["affiliation_status"]="NOT_VERIFIED_TRUNCATED_AUTHORS"
            else:
                raise ValueError("Missing direct affiliation without truncation evidence")
        p["promotion"]=False
    ids=[p["paper_id"] for p in normalized]
    if len(ids)!=len(set(ids)): raise ValueError("Duplicate work inside page")
    with db:
        db.execute("BEGIN IMMEDIATE")
        cursor,done,n,initial=db.execute("SELECT cursor,done,pages,initial_count FROM state").fetchone()
        if done or cursor!=expected_cursor: raise ValueError("Stale checkpoint")
        if initial is not None and initial!=meta["count"]: raise ValueError("Population changed; restart new snapshot rather than silently resume")
        if next_cursor and db.execute("SELECT 1 FROM pages WHERE input_cursor=?",(next_cursor,)).fetchone(): raise ValueError("Cursor cycle")
        for p in normalized:
            old=db.execute("SELECT doi FROM publications WHERE paper_id=?",(p["paper_id"],)).fetchone()
            if old:
                raise ValueError("Repeated work across pages; preserve rejected raw page")
            db.execute("INSERT INTO publications VALUES(?,?,?,?)",(p["paper_id"],p["doi"],canonical(p),n+1))
        db.execute("INSERT INTO pages VALUES(?,?,?,?,?,?)",(n+1,cursor,next_cursor,digest(response),canonical(response),dt.datetime.now(dt.timezone.utc).isoformat()))
        terminal=not rows or not next_cursor
        if terminal and db.execute("SELECT count(*) FROM publications").fetchone()[0]!=meta["count"]:
            raise ValueError("Terminal cursor count mismatch; checkpoint not advanced")
        db.execute("UPDATE state SET cursor=?,done=?,pages=?,initial_count=? WHERE singleton=1",(None if terminal else next_cursor,int(terminal),n+1,meta["count"]))
    return len(rows)

def summary(db):
    config,cursor,done,n,pop=db.execute("SELECT config,cursor,done,pages,initial_count FROM state").fetchone()
    distinct=db.execute("SELECT count(*) FROM publications").fetchone()[0]
    counts={}
    for (payload,) in db.execute("SELECT payload FROM publications"):
        status=json.loads(payload)["affiliation_status"]
        counts[status]=counts.get(status,0)+1
    raw_count=0
    for raw,sha in db.execute("SELECT raw,sha256 FROM pages ORDER BY page"):
        parsed=json.loads(raw)
        if digest(parsed)!=sha: raise ValueError("Raw page checksum mismatch")
        raw_count+=len(parsed["results"])
    if db.execute("PRAGMA integrity_check").fetchone()[0]!="ok": raise ValueError("SQLite integrity check failed")
    if done and distinct!=pop: raise ValueError("Terminal cursor count mismatch; not a complete snapshot")
    return {"scope":json.loads(config),"pages":n,"unique_works":distinct,"raw_rows":raw_count,"affiliation_status_counts":counts,"population_at_start":pop,"cursor_exhausted":bool(done),"checkpoint_present":bool(cursor),"promotion":False}

def run(path,start,end,size,budget):
    if not 1<=budget<=10: raise ValueError("Page budget must be 1..10")
    path.parent.mkdir(parents=True,exist_ok=True)
    db,config=connect(path,start,end,size)
    try:
        for _ in range(budget):
            cursor,done=db.execute("SELECT cursor,done FROM state").fetchone()
            if done: break
            filters=f"institutions.id:I848706,from_publication_date:{start},to_publication_date:{end}"
            response=get(BASE,{"filter":filters,"sort":config["sort"],"per_page":size,"cursor":cursor})
            try:
                commit_page(db,config,cursor,response)
            except (ValueError,KeyError,TypeError,sqlite3.IntegrityError):
                # Preserve rejected response separately without advancing the cursor.
                quarantine=path.parent/"quarantine"
                quarantine.mkdir(exist_ok=True)
                target=quarantine/(digest(response)+".json")
                with target.open("w",encoding="utf-8") as f: f.write(canonical(response))
                raise
        print(json.dumps(summary(db)))
    finally:
        db.close()

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--db",type=Path,required=True);p.add_argument("--start",required=True);p.add_argument("--end",required=True)
    p.add_argument("--size",type=int,default=10);p.add_argument("--pages",type=int,default=1)
    a=p.parse_args();run(a.db,a.start,a.end,a.size,a.pages)
