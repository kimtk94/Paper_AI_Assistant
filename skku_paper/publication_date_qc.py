"""Immutable staging date normalization; no production promotion."""
import argparse, calendar, collections, datetime as dt, hashlib, json, re, sqlite3, tempfile, zipfile
from pathlib import Path

ARCHIVE_SHA = "c6812392c84cad0708a108a57be3657d98b9268db33ad4f4f405122e2164349b"
DB_SHA = "dd11153ef78927c010546c29b1b60426008a4fe3f35a86071d644dfd8ae364cb"
START, END = "2020-01-01", "2026-11-30"
MONTHS = {m.lower(): i for i,m in enumerate(calendar.month_abbr) if i}
MONTHS.update({m.lower(): i for i,m in enumerate(calendar.month_name) if i})

def require(ok, msg):
    if not ok: raise ValueError(msg)

def sha(b): return hashlib.sha256(b).hexdigest()

def month(s):
    return int(s) if str(s).isdigit() else MONTHS[str(s).lower()]

def interval(y, m=None, d=None, last=None):
    y=int(y)
    if m is None:
        require(d is None and last is None,"day without month")
        return (str(y), f"{y:04d}-01-01", f"{y:04d}-12-31", "YEAR")
    m=month(m)
    if last is not None:
        last=month(last)
        require(last>=m,"cross-year month range")
        return (f"{y:04d}-{m:02d}/{y:04d}-{last:02d}",dt.date(y,m,1).isoformat(),dt.date(y,last,calendar.monthrange(y,last)[1]).isoformat(),"MONTH_RANGE")
    if d is None:
        return (f"{y:04d}-{m:02d}",dt.date(y,m,1).isoformat(),dt.date(y,m,calendar.monthrange(y,m)[1]).isoformat(),"MONTH")
    date=dt.date(y,m,int(d)).isoformat()
    return (date,date,date,"DAY")

def parse_date(x):
    try:
        if x.get("medline_date"):
            s=x["medline_date"]
            # In a month range with a trailing day, the day has ambiguous scope.
            m=re.fullmatch(r"(\d{4}) ([A-Za-z]+)[-/]([A-Za-z]+)(?: \d{1,2})?",s)
            if m:return interval(m[1],m[2],last=m[3])
            return None
        if not x.get("year"):return None
        if x.get("season"):
            m=re.fullmatch(r"([A-Za-z]+)[-/]([A-Za-z]+)",x["season"])
            if m:return interval(x["year"],m[1],last=m[2])
            return None
        return interval(x["year"],x.get("month"),x.get("day"))
    except (ValueError,KeyError,TypeError,OverflowError):
        return None

def relation(v):
    if v is None:return "UNKNOWN"
    if v[2]<START:return "BEFORE"
    if v[1]>END:return "AFTER"
    if v[1]>=START and v[2]<=END:return "WITHIN"
    return "BOUNDARY"

def normalize(dates):
    issue=[parse_date(x) for x in dates if x["kind"]=="journal_issue"]
    online=[parse_date(x) for x in dates if x["kind"]=="article_date" and x.get("attributes",{}).get("DateType")=="Electronic"]
    def single(xs):
        if not xs:return None,False
        return (xs[0],False) if len(xs)==1 and xs[0] else (None,True)
    i,ibad=single(issue); e,ebad=single(online)
    ir,er=relation(i),relation(e)
    chosen=e or i
    basis="ELECTRONIC" if e else "JOURNAL_ISSUE" if i else "UNKNOWN"
    if ibad or ebad: status="HOLD_DATE_UNPARSED_OR_MULTIPLE"
    elif er=="WITHIN" and ir=="BEFORE":status="HOLD_BOUNDARY_CONFLICT"
    elif er=="WITHIN":status="IN_SCOPE_ELECTRONIC"
    elif er=="BEFORE" and ir in ("WITHIN","BOUNDARY"):status="HOLD_BOUNDARY_CONFLICT"
    elif er=="AFTER" and ir=="WITHIN":status="HOLD_BOUNDARY_CONFLICT"
    elif e and er=="BOUNDARY":status="HOLD_DATE_BOUNDARY"
    elif not e and ir=="WITHIN":status="IN_SCOPE_ISSUE"
    elif not e and ir=="BOUNDARY":status="HOLD_DATE_BOUNDARY"
    elif chosen:status="OUT_OF_SCOPE_BEFORE" if relation(chosen)=="BEFORE" else "OUT_OF_SCOPE_AFTER"
    else:status="HOLD_DATE_UNKNOWN"
    return i,e,chosen,basis,status

def snapshot(db,t,exclude_date=False):
    cols=[x[1] for x in db.execute(f'PRAGMA table_info("{t}")') if not (exclude_date and x[1]=="publication_date")]
    h=hashlib.sha256()
    for row in db.execute('SELECT '+','.join('"'+c+'"' for c in cols)+f' FROM "{t}" ORDER BY rowid'):
        h.update(json.dumps(row,ensure_ascii=False,separators=(",",":")).encode()+b"\n")
    return h.hexdigest()

def run(archive,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"catalog.sqlite"
        require(sha(Path(archive).read_bytes())==ARCHIVE_SHA,"archive hash")
        with zipfile.ZipFile(archive) as z:
            require(z.testzip() is None,"ZIP CRC")
            b=z.read("staging_5004.sqlite");require(sha(b)==DB_SHA,"DB hash");p.write_bytes(b)
        db=sqlite3.connect(p)
        try:
            db.execute("PRAGMA foreign_keys=ON")
            require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","input integrity")
            tables=[x[0] for x in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
            before={t:snapshot(db,t,t=="publications") for t in tables}
            old_dates=dict(db.execute("SELECT paper_id,publication_date FROM publications WHERE source!='PubMed'"))
            rows=db.execute("SELECT d.paper_id,d.dates_json,p.publication_date FROM pubmed_source_details d JOIN publications p USING(paper_id) WHERE p.source='PubMed' ORDER BY d.paper_id").fetchall()
            require(len(rows)==4984 and all(r[2] is None for r in rows),"input count or date changed")
            counts=collections.Counter(); precision=collections.Counter(); years=collections.Counter(); holds=[]
            with db:
                db.execute("""CREATE TABLE publication_date_qc(paper_id TEXT PRIMARY KEY REFERENCES publications(paper_id),issue_json TEXT,electronic_json TEXT,selected_json TEXT,basis TEXT NOT NULL,scope_status TEXT NOT NULL,policy TEXT NOT NULL)""")
                for pid,raw,_ in rows:
                    i,e,c,basis,status=normalize(json.loads(raw))
                    db.execute("INSERT INTO publication_date_qc VALUES(?,?,?,?,?,?,?)",(pid,json.dumps(i),json.dumps(e),json.dumps(c),basis,status,"DATE_SCOPE_V1_20261130"))
                    counts[status]+=1
                    if c:precision[c[3]]+=1
                    # Only unambiguous in-scope dates enter canonical field; ISO partial dates retain precision.
                    if status.startswith("IN_SCOPE"):
                        db.execute("UPDATE publications SET publication_date=? WHERE paper_id=?",(c[0] if c[3]!="MONTH_RANGE" else None,pid))
                        years[c[1][:4]]+=1
                    else: holds.append({"paper_id":pid,"issue":i,"electronic":e,"selected":c,"status":status})
                require(before=={t:snapshot(db,t,t=="publications") for t in tables},"existing non-date data changed")
                require(old_dates==dict(db.execute("SELECT paper_id,publication_date FROM publications WHERE source!='PubMed'")),"non-PubMed dates changed")
                require(db.execute("SELECT count(*) FROM publication_date_qc").fetchone()[0]==4984,"QC coverage")
                require(db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0]==0,"promotion")
                require(not db.execute("PRAGMA foreign_key_check").fetchall() and db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","output integrity")
            restored=db.execute("SELECT count(*) FROM publications WHERE source='PubMed' AND publication_date IS NOT NULL").fetchone()[0]
            future=db.execute("""SELECT count(*) FROM publication_date_qc WHERE json_extract(issue_json,'$[1]')>'2026-11-30' AND scope_status='IN_SCOPE_ELECTRONIC'""").fetchone()[0]
        finally:db.close()
        final=out/"staging_date_qc.sqlite";final.write_bytes(p.read_bytes())
    (out/"date_holds.jsonl").write_text("".join(json.dumps(r)+"\n" for r in holds),encoding="utf8")
    report=dict(status="DATE_QC_STAGING",pubmed=4984,scope_counts=dict(counts),precision_counts=dict(precision),in_scope_year_counts=dict(years),canonical_dates_restored=restored,future_issue_online_in_scope=future,non_date_rows_preserved=True,production_promoted=False,sqlite_sha256=sha(final.read_bytes()),scope_start=START,scope_end=END)
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report,sort_keys=True))

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",required=True);p.add_argument("--out",required=True)
    a=p.parse_args();run(a.archive,a.out)
