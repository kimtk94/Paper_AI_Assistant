"""Discover DOI candidates for missing identifiers, never impute or mutate originals."""
import argparse,json,sqlite3,tempfile,urllib.parse,shutil
from pathlib import Path
from collections import Counter
import pubmed_incremental as p
from qc_hold_pilot import ARTIFACT,ZIP_SHA,DB_SHA
from pubmed_external_qc import fetch
from audit_pubmed_readback import require,norm_doi,norm_pmid,title_key

def candidates(row,items):
    title=title_key(row.get("title"))
    authors={title_key(a.get("last_name")) for a in row.get("authors",[]) if a.get("last_name")}
    year=str(row.get("canonical_year") or "")
    journal=title_key(row.get("journal"))
    matches={}
    for m in items:
        doi=norm_doi(m.get("DOI"))
        if not doi or not title or not any(title_key(t)==title for t in m.get("title",[])):continue
        names={title_key(a.get("family")) for a in m.get("author",[]) if a.get("family")}
        years={str(v[0]) for k in ("published-online","published-print","issued","published") for v in m.get(k,{}).get("date-parts",[]) if v}
        journals={title_key(t) for t in m.get("container-title",[]) + m.get("short-container-title",[])}
        if authors & names and year and year in years and journal and journal in journals:matches[doi]=m
    return sorted(matches)

def mirror_dois(row,records):
    exact=[r for r in records if r.get("source")=="MED" and norm_pmid(r.get("pmid") or r.get("id"))==row["pmid"]]
    if len(exact)!=1 or not title_key(row.get("title")) or title_key(exact[0].get("title"))!=title_key(row["title"]):return []
    doi=norm_doi(exact[0].get("doi"))
    return [doi] if doi else []

def decide(cross,mirror,existing):
    if len(cross)>1 or len(mirror)>1:return "HOLD_AMBIGUOUS"
    if cross and mirror and cross!=mirror:return "HOLD_SOURCE_CONFLICT"
    if not cross:return "HOLD_NO_PUBLISHER_MATCH"
    if cross[0] in existing:return "HOLD_EXISTING_DOI"
    return "DOI_RECOVERY_CANDIDATE_DUAL_SOURCE" if mirror==cross else "DOI_RECOVERY_CANDIDATE_PUBLISHER_ONLY"

def run(repo,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"source_db_modified":False,"resolved":0}
    results=[]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            archive=Path(tmp)/"unified.zip";p.download(repo,ARTIFACT,ZIP_SHA,archive)
            with p.checked_zip(archive,ZIP_SHA) as z:
                path=Path(tmp)/"unified.sqlite"
                with z.open("unified_pubmed_26174.sqlite") as src,path.open("xb") as dst:shutil.copyfileobj(src,dst)
            require(p.file_sha(path)==DB_SHA,"source digest")
            with sqlite3.connect(path.as_uri()+"?mode=ro",uri=True) as db:
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","integrity")
                rows=db.execute("SELECT pmid,raw_json,record_sha256,date_status FROM population_review WHERE source_status='HOLD_DOI_MISSING_OR_CONFLICT' ORDER BY CAST(pmid AS INTEGER)").fetchall()
                require(len(rows)==31,"missing DOI scope")
                existing={norm_doi(x[0]) for x in db.execute("SELECT doi FROM pubmed_population_records UNION SELECT doi FROM publications") if x[0]}
                for pmid,raw,digest,date_status in rows:
                    row=json.loads(raw);require(p.sha(raw.encode())==digest and row["pmid"]==pmid and not norm_doi(row.get("doi")),"source identity")
                    item={"pmid":pmid,"record_sha256":digest,"date_status":date_status,"sources":[]}
                    try:
                        urls={"crossref":"https://api.crossref.org/works?"+urllib.parse.urlencode({"query.bibliographic":row["title"],"rows":10}),
                              "europepmc":"https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode({"query":"EXT_ID:"+pmid+" AND SRC:MED","format":"json","resultType":"core","pageSize":10})}
                        data={}
                        for source,url in urls.items():
                            status,b=fetch(url)
                            name=pmid+"_"+source+".json";(out/name).write_bytes(b)
                            item["sources"].append({"source":source,"url":url,"http_status":status,"raw_file":name,"raw_sha256":p.sha(b)})
                            data[source]=json.loads(b) if status==200 else {}
                        cross=candidates(row,data["crossref"].get("message",{}).get("items",[]))
                        mirror=mirror_dois(row,data["europepmc"].get("resultList",{}).get("result",[]))
                        # A mirror of PubMed is not independent evidence of affiliation.
                        item.update(publisher_candidates=cross,mirror_candidates=mirror,decision=decide(cross,mirror,existing))
                    except Exception as exc:item.update(decision="HOLD_SOURCE_ERROR",error_type=type(exc).__name__)
                    results.append(item)
            require(p.file_sha(path)==DB_SHA,"source changed")
        # Same candidate assigned to multiple new PMIDs is an unresolved collision.
        counts=Counter(r["publisher_candidates"][0] for r in results if r["decision"].startswith("DOI_RECOVERY_CANDIDATE"))
        for r in results:
            if r["decision"].startswith("DOI_RECOVERY_CANDIDATE") and counts[r["publisher_candidates"][0]]>1:r["decision"]="HOLD_NEW_DOI_COLLISION"
        report.update(status="HOLD_SOURCE_ERRORS" if any(r["decision"]=="HOLD_SOURCE_ERROR" for r in results) else "DOI_DISCOVERY_EXECUTED",requested=31,checked=len(results),source_responses=sum(len(r["sources"]) for r in results),decisions=dict(Counter(r["decision"] for r in results)))
    except Exception as exc:report["error"]=type(exc).__name__+": "+str(exc)[:200]
    (out/"evidence.jsonl").write_bytes(p.jsonl(results))
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True))
    print(json.dumps(report))
    return report["status"]=="DOI_DISCOVERY_EXECUTED"

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True)
    args=a.parse_args();raise SystemExit(0 if run(args.repo,args.out) else 1)
