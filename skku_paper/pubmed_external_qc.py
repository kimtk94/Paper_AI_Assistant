"""Bounded publisher-metadata and Europe PMC cross-check; no production promotion."""
import argparse
from collections import Counter
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from audit_pubmed_readback import read_zip,audit_pilot,norm_doi,norm_pmid,title_key,require,PILOT_SHA

AUDIT_SHA="f0ad6b584744cff4ee455897b8233db348454e71f2a399d6bb7a499235cc3705"
SKKU=re.compile(r"\bsung\s*kyun\s*kwan\s+university\b",re.I)
ROR="04q78tk20"

def explicit(a):
    if not isinstance(a,dict): return False
    return bool(SKKU.search(str(a.get("name") or a.get("affiliation") or "")) or any(str(i.get("id","")).rstrip("/").lower() in (ROR,"https://ror.org/"+ROR) for i in a.get("id",[]) if isinstance(i,dict))) if isinstance(a.get("id",[]),list) else bool(SKKU.search(str(a.get("name") or a.get("affiliation") or "")))

def fetch(url):
    for attempt in range(3):
        time.sleep(.5)
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"SKKU-Paper-QC/1.0 (bounded academic metadata audit)","Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=30) as r:
                b=r.read(5_000_001)
                if len(b)>5_000_000: raise ValueError("response cap")
                return r.status,b
        except urllib.error.HTTPError as exc:
            if exc.code==404: return 404,exc.read(100_000)
            if exc.code not in (429,500,502,503,504) or attempt==2: raise
            delay=exc.headers.get("Retry-After","3")
            time.sleep(min(30,int(delay)) if delay.isdigit() else 3)
        except OSError:
            if attempt==2: raise
            time.sleep(2**(attempt+1))

def title_matches(row,titles):
    key=title_key(row.get("title"))
    return bool(key and any(title_key(t)==key for t in titles))

def crossref(row,d):
    r=d["message"]
    if norm_doi(r.get("DOI"))!=row["doi"]: return "HOLD_DOI_MISMATCH",[]
    if not title_matches(row,r.get("title",[])): return "HOLD_TITLE_MISMATCH",[]
    evidence=[]
    for a in r.get("author",[]):
        for aff in a.get("affiliation",[]):
            if explicit(aff): evidence.append({"name":a.get("family"),"affiliation":aff})
    return ("PUBLISHER_DOI_TITLE_EXPLICIT_SKKU" if evidence else "PUBLISHER_DOI_TITLE_ONLY"),evidence

def europe(row,d):
    records=d["resultList"]["result"]
    exact=[r for r in records if r.get("source")=="MED" and norm_pmid(r.get("pmid") or r.get("id"))==row["pmid"]]
    if not exact: return "NOT_FOUND_MED_PMID",[]
    if len(exact)!=1: return "HOLD_MULTIPLE_MED_RECORDS",[]
    r=exact[0]
    if norm_doi(r.get("doi"))!=row["doi"]: return "HOLD_DOI_MISMATCH",[]
    if not title_matches(row,[r.get("title")]): return "HOLD_TITLE_MISMATCH",[]
    evidence=[]
    for a in (r.get("authorList") or {}).get("author",[]):
        for aff in (a.get("authorAffiliationDetailsList") or {}).get("authorAffiliation",[]):
            if explicit(aff): evidence.append({"name":a.get("fullName"),"affiliation":aff})
    return ("MED_MIRROR_ID_TITLE_SKKU" if evidence else "MED_MIRROR_ID_TITLE_ONLY"),evidence

def run(pilot,audit,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"fulltext_reviewed":0}
    results=[]
    try:
        with read_zip(pilot,PILOT_SHA) as z: rows=audit_pilot(z)
        with read_zip(audit,AUDIT_SHA) as z:
            a=json.loads(z.read("report.json"))
            require(a["status"]=="READBACK_AND_LOCAL_JOIN_COMPLETE" and a["audited_articles"]==len(rows) and a["production_promoted"] is False,"readback prerequisite")
            c=z.read("identifier_comparison.jsonl")
            require(hashlib.sha256(c).hexdigest()==a["comparison_sha256"],"comparison SHA mismatch")
            comp=[json.loads(x) for x in c.splitlines()]
            require(len(comp)==len(rows) and {(r["pmid"],r["doi"]) for r in comp}=={(r["pmid"],r["doi"]) for r in rows},"comparison identity mismatch")
        require(len(rows)==40,"pilot cap")
        for row in rows:
            p=row["pmid"];doi=row["doi"]
            sources=[("Crossref","https://api.crossref.org/works/"+urllib.parse.quote(doi,safe="/"),crossref),("EuropePMC","https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode({"query":"EXT_ID:"+p+" AND SRC:MED","format":"json","resultType":"core","pageSize":10}),europe)]
            for source,url,check in sources:
                entry={"pmid":p,"doi":doi,"source":source,"url":url,"checked_at":dt.datetime.now(dt.timezone.utc).isoformat()}
                try:
                    status,raw=fetch(url)
                    name=f"{p}_{source}.json"
                    (out/name).write_bytes(raw)
                    entry.update(http_status=status,raw_file=name,raw_sha256=hashlib.sha256(raw).hexdigest())
                    verdict,evidence=("NOT_FOUND",[]) if status==404 else check(row,json.loads(raw))
                    entry.update(status=verdict,affiliation_evidence=evidence)
                except (OSError,ValueError,KeyError,TypeError) as e:
                    entry.update(status="SOURCE_ERROR",error=type(e).__name__+": "+str(e)[:200])
                results.append(entry)
        pub={r["pmid"] for r in results if r["status"]=="PUBLISHER_DOI_TITLE_EXPLICIT_SKKU"}
        mirror={r["pmid"] for r in results if r["status"]=="MED_MIRROR_ID_TITLE_SKKU"}
        holds={r["pmid"] for r in results if r["status"].startswith("HOLD") or r["status"]=="SOURCE_ERROR"}
        counts={s:dict(Counter(r["status"] for r in results if r["source"]==s)) for s in ("Crossref","EuropePMC")}
        report.update(status="EXTERNAL_QC_EXECUTED" if not any(r["status"]=="SOURCE_ERROR" for r in results) else "HOLD_SOURCE_ERRORS",requested=len(rows),source_checks=len(results),status_counts=counts,publisher_affiliation_evidence=len(pub),publisher_affiliation_without_conflicts=len(pub-holds),mirror_affiliation_evidence=len(mirror),records_with_conflicts_or_errors=len(holds),publisher_unverified_or_held=len(rows)-len(pub-holds),scope="Crossref publisher metadata is separately sourced; Europe PMC MED is a mirror of PubMed, not independent affiliation confirmation. No fulltext review or production promotion.")
    except Exception as exc: report["error"]=type(exc).__name__+": "+str(exc)[:500]
    file=out/"external_qc.jsonl"
    file.write_text("".join(json.dumps(r,ensure_ascii=False,sort_keys=True)+"\n" for r in results),encoding="utf8")
    report["qc_sha256"]=hashlib.sha256(file.read_bytes()).hexdigest()
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="EXTERNAL_QC_EXECUTED"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("pilot","audit","out"): p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.pilot,a.audit,a.out) else 1)
