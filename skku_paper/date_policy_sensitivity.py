"""Compare explicit publication date channels, without changing QC decisions."""
import argparse,collections,json,sqlite3,tempfile,shutil,hashlib
from pathlib import Path
import pubmed_incremental as p
from qc_hold_pilot import ARTIFACT,ZIP_SHA,DB_SHA
from publication_date_qc import parse_date,relation
from audit_pubmed_readback import require

def channel(values):
    if not values:return "MISSING",None
    if len(values)!=1 or values[0] is None:return "UNPARSED_OR_MULTIPLE",None
    return relation(values[0]),values[0]

def analyze(db):
    out={k:collections.Counter() for k in ("counts","issue_year","electronic_year","strict_year","joint_channels")}
    out.update(source_hold=0,source_pass=0,n=0)
    for pmid,raw,digest,source_status,disposition,selected in db.execute("SELECT pmid,raw_json,record_sha256,source_status,disposition,selected_date_json FROM population_review"):
        require(p.sha(raw.encode())==digest,"record hash")
        r=json.loads(raw);require(r["pmid"]==pmid,"record identity")
        out["n"]+=1
        if source_status!="STAGED_SOURCE_METADATA":
            out["source_hold"]+=1;continue
        out["source_pass"]+=1
        dates=r.get("publication_dates",[])
        i,iv=channel([parse_date(x) for x in dates if x["kind"]=="journal_issue"])
        e,ev=channel([parse_date(x) for x in dates if x["kind"]=="article_date" and x.get("attributes",{}).get("DateType")=="Electronic"])
        out["joint_channels"][i+"|"+e]+=1
        strict=disposition=="STAGED_SOURCE_DATE_QC";issue=i=="WITHIN";online=e=="WITHIN";either=issue or online
        for k,flag in (("strict",strict),("issue",issue),("electronic",online),("either",either),("both",issue and online),("either_not_strict",either and not strict),("strict_not_issue",strict and not issue),("strict_not_either",strict and not either)):
            out["counts"][k]+=int(flag)
        if issue:out["issue_year"][iv[1][:4]]+=1
        if online:out["electronic_year"][ev[1][:4]]+=1
        if strict:out["strict_year"][json.loads(selected)[1][:4]]+=1
    require(out["source_pass"]+out["source_hold"]==out["n"],"source reconciliation")
    c=out["counts"];require(c["issue"]+c["electronic"]-c["both"]==c["either"],"union reconciliation")
    require(sum(out["joint_channels"].values())==out["source_pass"],"channel reconciliation")
    return out

def run(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","policy_changed":False,"production_promoted":False}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            archive=Path(tmp)/"source.zip";p.download(repo,ARTIFACT,ZIP_SHA,archive)
            with p.checked_zip(archive,ZIP_SHA) as z:
                path=Path(tmp)/"source.sqlite"
                with z.open("unified_pubmed_26174.sqlite") as src,path.open("xb") as dst:shutil.copyfileobj(src,dst)
            require(p.file_sha(path)==DB_SHA,"source digest")
            with sqlite3.connect(path.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","integrity")
                r=analyze(db)
            require(r["n"]==26174 and r["source_pass"]==26092 and r["counts"]["strict"]==25628,"baseline")
            require(p.file_sha(path)==DB_SHA,"source changed")
            report.update(r,status="DATE_POLICY_SENSITIVITY_VERIFIED",source_db_sha256=DB_SHA)
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:300]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True))
    print(json.dumps(report))
    return report["status"]=="DATE_POLICY_SENSITIVITY_VERIFIED"
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True)
    args=a.parse_args();raise SystemExit(0 if run(args.repo,args.out) else 1)
