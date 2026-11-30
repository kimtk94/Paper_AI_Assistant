"""Retry only missing Europe PMC responses; replay all existing evidence."""
import argparse,json,sqlite3,tempfile,shutil,urllib.parse
from pathlib import Path
from collections import Counter
import pubmed_incremental as p
from qc_missing_doi import ARTIFACT,ZIP_SHA,DB_SHA,candidates,mirror_dois,decide
from pubmed_external_qc import fetch
from audit_pubmed_readback import require,norm_doi
PRIOR=15351819746
DIGEST="a96f03166c15789ea9ef300abe8712417a887b5a348d07dbcab8696e4855dfd7"
RETRY={"39293837","42790935"}
def run(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"source_db_modified":False,"resolved":0}
    results=[]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp);a=d/"source.zip";p.download(repo,ARTIFACT,ZIP_SHA,a)
            with p.checked_zip(a,ZIP_SHA) as z:
                path=d/"source.sqlite"
                with z.open("unified_pubmed_26174.sqlite") as s,path.open("xb") as t:shutil.copyfileobj(s,t)
            require(p.file_sha(path)==DB_SHA,"source digest")
            prior=d/"prior.zip";p.download(repo,PRIOR,DIGEST,prior)
            with sqlite3.connect(path.as_uri()+"?mode=ro&immutable=1",uri=True) as db,p.checked_zip(prior,DIGEST) as z:
                old=json.loads(z.read("report.json"));require(old["status"]=="HOLD_SOURCE_ERRORS" and old["checked"]==31,"prior state")
                entries=[json.loads(x) for x in z.read("evidence.jsonl").splitlines()]
                rows={r[0]:r[1:] for r in db.execute("SELECT pmid,raw_json,record_sha256,date_status FROM population_review WHERE source_status='HOLD_DOI_MISSING_OR_CONFLICT'")}
                require(len(entries)==len(rows)==31 and {e["pmid"] for e in entries}==set(rows),"scope")
                require({e["pmid"] for e in entries if e["decision"]=="HOLD_SOURCE_ERROR"}==RETRY,"retry scope")
                existing={norm_doi(x[0]) for x in db.execute("SELECT doi FROM pubmed_population_records UNION SELECT doi FROM publications") if x[0]}
                for e in entries:
                    pmid=e["pmid"];raw,digest,date=rows[pmid];row=json.loads(raw)
                    require(p.sha(raw.encode())==digest==e["record_sha256"] and date==e["date_status"],"record binding")
                    data={}
                    for s in e["sources"]:
                        b=z.read(s["raw_file"]);require(p.sha(b)==s["raw_sha256"],"response hash")
                        (out/s["raw_file"]).write_bytes(b);data[s["source"]]=json.loads(b) if s["http_status"]==200 else {}
                    if pmid in RETRY:
                        require(set(data)=={"crossref"},"missing source mismatch")
                        url="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode({"query":"EXT_ID:"+pmid+" AND SRC:MED","format":"json","resultType":"core","pageSize":10})
                        try:
                            status,b=fetch(url);name=pmid+"_europepmc.json";(out/name).write_bytes(b)
                            e["sources"].append({"source":"europepmc","url":url,"http_status":status,"raw_file":name,"raw_sha256":p.sha(b)})
                            data["europepmc"]=json.loads(b) if status==200 else {};e.pop("error_type",None)
                        except Exception as exc:
                            e["error_type"]=type(exc).__name__;results.append(e);continue
                    require(set(data)=={"crossref","europepmc"},"response scope")
                    c=candidates(row,data["crossref"].get("message",{}).get("items",[]))
                    m=mirror_dois(row,data["europepmc"].get("resultList",{}).get("result",[]))
                    verdict=decide(c,m,existing)
                    if pmid not in RETRY:require(c==e["publisher_candidates"] and m==e["mirror_candidates"] and verdict==e["decision"],"prior replay")
                    e.update(publisher_candidates=c,mirror_candidates=m,decision=verdict);results.append(e)
            require(p.file_sha(path)==DB_SHA,"source changed")
        counts=Counter(e["publisher_candidates"][0] for e in results if e["decision"].startswith("DOI_RECOVERY_CANDIDATE"))
        for e in results:
            if e["decision"].startswith("DOI_RECOVERY_CANDIDATE") and counts[e["publisher_candidates"][0]]>1:e["decision"]="HOLD_NEW_DOI_COLLISION"
        report.update(status="HOLD_SOURCE_ERRORS" if any(e["decision"]=="HOLD_SOURCE_ERROR" for e in results) else "DOI_RETRY_EXECUTED",prior_replayed=29,retry_requested=2,checked=len(results),source_responses=sum(len(e["sources"]) for e in results),decisions=dict(Counter(e["decision"] for e in results)))
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:300]
    (out/"evidence.jsonl").write_bytes(p.jsonl(results))
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True));print(json.dumps(report))
    return report["status"]=="DOI_RETRY_EXECUTED"
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True)
    args=a.parse_args();raise SystemExit(0 if run(args.repo,args.out) else 1)
