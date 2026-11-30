"""Bounded Crossref verification for held PubMed records. Never mutate source database."""
import argparse, json, sqlite3, tempfile, urllib.parse
from pathlib import Path
from collections import Counter
import pubmed_incremental as p
from pubmed_external_qc import fetch,crossref
from audit_pubmed_readback import require,norm_doi,norm_pmid,title_key
ARTIFACT=15350700888
ZIP_SHA="1a395e1b4c6ca876c3defdc7e7fce53aa9e1db9f3311e9853edf69a0c93de5e7"
DB_SHA="cff85d04b85cb62a8503ac526b020b61f7df480dc80b43c1058a68904a597c98"

def selection(rows):
    groups={"HOLD_EXISTING_CATALOG_DOI":[],"HOLD_AFFILIATION_UNCONFIRMED":[],"HOLD_DATE":[]}
    for r in rows:
        key=r["source_status"] if r["source_status"] in groups else r["disposition"]
        if key in groups and r["doi"]:groups[key].append(r)
    for k in groups:groups[k].sort(key=lambda r:int(r["pmid"]))
    return groups["HOLD_EXISTING_CATALOG_DOI"]+groups["HOLD_AFFILIATION_UNCONFIRMED"][:12]+groups["HOLD_DATE"][:12]

def alias_candidate(row,links):
    return bool(links and len({x["paper_id"] for x in links})==1 and all(
        norm_doi(x["doi"])==row["doi"] and title_key(x["title"])==title_key(row["title"])
        and (not x["pmid"] or norm_pmid(x["pmid"])==row["pmid"]) for x in links))

def decision(row,status,alias):
    if status!="PUBLISHER_DOI_TITLE_EXPLICIT_SKKU":return "HOLD_EXTERNAL_EVIDENCE_INCOMPLETE"
    if not row["date_status"].startswith("IN_SCOPE"):return "HOLD_DATE_POLICY"
    if row["source_status"]=="HOLD_EXISTING_CATALOG_DOI":
        return "ALIAS_LINK_CANDIDATE" if alias else "HOLD_ALIAS_CONFLICT"
    if row["source_status"]=="HOLD_AFFILIATION_UNCONFIRMED":return "AFFILIATION_RECOVERY_CANDIDATE"
    return "HOLD_MANUAL_REVIEW"

def remaining(rows, prior):
    require({r["pmid"] for r in selection(rows)}==set(prior),"prior pilot coverage")
    return sorted([r for r in rows if r["source_status"]=="HOLD_AFFILIATION_UNCONFIRMED" and r["doi"] and r["pmid"] not in prior],key=lambda r:int(r["pmid"]))

def run(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"source_db_modified":False,"resolved":0}
    results=[]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            archive=Path(tmp)/"unified.zip";p.download(repo,ARTIFACT,ZIP_SHA,archive)
            with p.checked_zip(archive,ZIP_SHA) as z:
                path=Path(tmp)/"unified.sqlite"
                import shutil
                with z.open("unified_pubmed_26174.sqlite") as src,path.open("xb") as dst:shutil.copyfileobj(src,dst)
            require(p.file_sha(path)==DB_SHA,"database digest")
            with sqlite3.connect(path.as_uri()+"?mode=ro",uri=True) as db:
                db.row_factory=sqlite3.Row
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","integrity")
                rows=[dict(r) for r in db.execute("SELECT pmid,doi,title,source_status,date_status,disposition,record_sha256,raw_json FROM population_review WHERE disposition!='STAGED_SOURCE_DATE_QC'")]
                require(len(rows)==546 and all(p.sha(r["raw_json"].encode())==r["record_sha256"] for r in rows),"hold scope")
                prior_archive=Path(tmp)/"pilot.zip"
                digest="4bd0bbc57b96ea542f58231b241df46164bd593c5c78861a4c21664a78e6343b"
                p.download(repo,15351567525,digest,prior_archive)
                with p.checked_zip(prior_archive,digest) as z:
                    old=json.loads(z.read("report.json"))
                    require(old["status"]=="QC_PILOT_EXECUTED" and old["checked"]==27,"pilot state")
                    entries=[json.loads(x) for x in z.read("evidence.jsonl").splitlines()]
                    by_id={r["pmid"]:r for r in rows}
                    require(len(entries)==len({e["pmid"] for e in entries})==27,"pilot identity")
                    for e in entries:
                        r=by_id[e["pmid"]]
                        require(e["record_sha256"]==r["record_sha256"] and e["doi"]==r["doi"],"prior source hash")
                        raw=z.read(e["raw_file"])
                        require(p.sha(raw)==e["raw_sha256"],"prior evidence hash")
                        status,ev=("NOT_FOUND",[]) if e["http_status"]==404 else crossref(r,json.loads(raw))
                        require(status==e["external_status"] and len(ev)==e["explicit_affiliation_count"],"prior replay")
                        links=[dict(x) for x in db.execute("SELECT p.paper_id,p.pmid,p.doi,p.title FROM population_catalog_links l JOIN publications p USING(paper_id) WHERE l.pmid=?",(r["pmid"],))]
                        require(decision(r,status,alias_candidate(r,links))==e["decision"],"prior decision replay")
                chosen=remaining(rows,{e["pmid"] for e in entries});require(len(chosen)==36,"remaining affiliation coverage")
                for row in chosen:
                    links=[dict(x) for x in db.execute("SELECT p.paper_id,p.pmid,p.doi,p.title FROM population_catalog_links l JOIN publications p USING(paper_id) WHERE l.pmid=?",(row["pmid"],))]
                    alias=alias_candidate(row,links)
                    url="https://api.crossref.org/works/"+urllib.parse.quote(row["doi"],safe="/")
                    item={k:row[k] for k in ("pmid","doi","source_status","date_status","record_sha256")}
                    item.update(url=url,local_alias=alias)
                    try:
                        status,raw=fetch(url)
                        name=row["pmid"]+"_crossref.json";(out/name).write_bytes(raw)
                        item.update(http_status=status,raw_file=name,raw_sha256=p.sha(raw))
                        if status==404:verdict,evidence="NOT_FOUND",[]
                        else:
                            parsed=json.loads(raw);verdict,evidence=crossref(row,parsed)
                            m=parsed["message"]
                            item["publisher_dates"]={k:m[k] for k in ("published-online","published-print","issued","published") if k in m}
                        item.update(external_status=verdict,explicit_affiliation_count=len(evidence),decision=decision(row,verdict,alias))
                    except Exception as exc:
                        item.update(external_status="SOURCE_ERROR",decision="HOLD_SOURCE_ERROR",error_type=type(exc).__name__)
                    results.append(item)
            require(p.file_sha(path)==DB_SHA,"source DB changed")
        report.update(status="HOLD_SOURCE_ERRORS" if any(x["external_status"]=="SOURCE_ERROR" for x in results) else "QC_PILOT_EXECUTED",prior_replayed=27,requested=len(chosen),checked=len(results),source_status_counts=dict(Counter(r["external_status"] for r in results)),decisions=dict(Counter(r["decision"] for r in results)))
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:300]
    (out/"evidence.jsonl").write_bytes(p.jsonl(results))
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True))
    print(json.dumps(report))
    return report["status"]=="QC_PILOT_EXECUTED"
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True)
    args=a.parse_args();raise SystemExit(0 if run(args.repo,args.out) else 1)
