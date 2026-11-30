"""Apply the existing date policy to 9,968 PubMed records; preserve old QC."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sqlite3
import tempfile
from publication_date_qc import normalize, snapshot, START, END
from pubmed_scaleout import checked_zip, file_sha, sha
from audit_pubmed_readback import require

ARCHIVE_SHA="66bec60d563b9798c7823e0187638d5afc73b2d826eb4873abd8eaafd93f9eb6"
DB_SHA="b9468140e580d130834c33fa546dd25cd9306c2eda3fbab4c4417bb42b8c5e35"
PRIOR_QC_SHA="957a204ef065c0462908d8ce00425a845d268bda92d1c62251dae82cda9d0d19"

def run(archive,prior_qc,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"external_verification":False}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"catalog.sqlite";old=Path(tmp)/"old.sqlite"
            with checked_zip(archive,ARCHIVE_SHA) as z:
                m=json.loads(z.read("report.json"))
                raw=z.read("staging_9988.sqlite")
                require(m["status"]=="EXPANSION_INTEGRATED_STAGING" and m["production_promoted"] is False and sha(raw)==DB_SHA==m["sqlite_sha256"],"catalog provenance")
                p.write_bytes(raw)
            with checked_zip(prior_qc,PRIOR_QC_SHA) as z:
                m=json.loads(z.read("report.json"))
                raw=z.read("staging_date_qc.sqlite")
                require(m["status"]=="DATE_QC_STAGING" and m["production_promoted"] is False and sha(raw)==m["sqlite_sha256"],"prior QC provenance")
                old.write_bytes(raw)
            with sqlite3.connect(old.as_uri()+"?mode=ro&immutable=1",uri=True) as prev:
                require(prev.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and not prev.execute("PRAGMA foreign_key_check").fetchall(),"prior integrity")
                prior={r[0]:r[1:] for r in prev.execute("SELECT q.*,p.publication_date FROM publication_date_qc q JOIN publications p USING(paper_id)")}
                require(len(prior)==4984,"prior QC count")
            db=sqlite3.connect(p)
            try:
                db.execute("PRAGMA foreign_keys=ON")
                require(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and not db.execute("PRAGMA foreign_key_check").fetchall(),"input integrity")
                tables=[x[0] for x in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
                before={t:snapshot(db,t,t=="publications") for t in tables}
                nonpub=dict(db.execute("SELECT paper_id,publication_date FROM publications WHERE source!='PubMed'"))
                rows=db.execute("SELECT d.paper_id,d.dates_json,p.publication_date FROM pubmed_source_details d JOIN publications p USING(paper_id) WHERE p.source='PubMed' ORDER BY d.paper_id").fetchall()
                require(len(rows)==9968 and len(nonpub)==20 and all(r[2] is None for r in rows),"input coverage")
                totals=Counter();new=Counter();years=Counter();precision=Counter();holds=[]
                with db:
                    db.execute("""CREATE TABLE publication_date_qc(paper_id TEXT PRIMARY KEY REFERENCES publications(paper_id),issue_json TEXT,electronic_json TEXT,selected_json TEXT,basis TEXT NOT NULL,scope_status TEXT NOT NULL,policy TEXT NOT NULL)""")
                    for pid,raw,_ in rows:
                        i,e,c,basis,status=normalize(json.loads(raw))
                        vals=(json.dumps(i),json.dumps(e),json.dumps(c),basis,status,"DATE_SCOPE_V1_20261130")
                        date=c[0] if status.startswith("IN_SCOPE") and c[3]!="MONTH_RANGE" else None
                        db.execute("INSERT INTO publication_date_qc VALUES(?,?,?,?,?,?,?)",(pid,*vals))
                        if date is not None:db.execute("UPDATE publications SET publication_date=? WHERE paper_id=?",(date,pid))
                        if pid in prior:require(prior[pid]==(*vals,date),"prior date QC drift")
                        else:new[status]+=1
                        totals[status]+=1
                        if c:precision[c[3]]+=1
                        if status.startswith("IN_SCOPE"):years[c[1][:4]]+=1
                        else:holds.append({"paper_id":pid,"issue":i,"electronic":e,"selected":c,"status":status})
                    require(set(prior)<=set(r[0] for r in rows) and sum(new.values())==4984,"prior/new coverage")
                    require(before=={t:snapshot(db,t,t=="publications") for t in tables},"non-date data drift")
                    require(nonpub==dict(db.execute("SELECT paper_id,publication_date FROM publications WHERE source!='PubMed'")),"non-PubMed date drift")
                    require(db.execute("SELECT count(*) FROM publication_date_qc").fetchone()[0]==9968 and db.execute("SELECT count(*) FROM publications WHERE promotion!=0").fetchone()[0]==0,"output coverage or promotion")
                    require(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and not db.execute("PRAGMA foreign_key_check").fetchall(),"output integrity")
                restored=db.execute("SELECT count(*) FROM publications WHERE source='PubMed' AND publication_date IS NOT NULL").fetchone()[0]
            finally:db.close()
            final=out/"staging_date_qc_9988.sqlite"
            with final.open("xb") as f:f.write(p.read_bytes())
            (out/"date_holds.jsonl").write_text("".join(json.dumps(r)+"\n" for r in holds),encoding="utf8")
            report.update(status="DATE_QC_9988_STAGING",pubmed=9968,prior_qc_reproduced=4984,new_qc=4984,scope_counts=dict(totals),new_scope_counts=dict(new),precision_counts=dict(precision),in_scope_year_counts=dict(years),canonical_dates_restored=restored,non_date_rows_preserved=True,sqlite_sha256=file_sha(final),scope_start=START,scope_end=END)
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report,sort_keys=True))
    return report["status"]=="DATE_QC_9988_STAGING"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("archive","prior-qc","out"):p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.archive,a.prior_qc,a.out) else 1)
