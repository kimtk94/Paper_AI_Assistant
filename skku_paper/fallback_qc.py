"""Bounded DOI fallback QC on an immutable previous pilot. No promotion."""
import argparse
import collections
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from pilot import doi_norm
from crossref_qc import SKKU, ROR

def request(url):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent":"SKKU-Paper-QC/0.2"})
            with urllib.request.urlopen(req, timeout=30) as response:
                return json.load(response)
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            if e.code not in (429,500,502,503,504) or attempt == 2: raise
            delay=e.headers.get("Retry-After","5")
            time.sleep(min(60,int(delay)) if delay.isdigit() else 5)
        except (TimeoutError,urllib.error.URLError):
            if attempt == 2: raise
            time.sleep(5*(attempt+1))

def title_key(title):
    return re.sub(r"[^\w]+","",str(title or "").casefold())

def explicit(name, identifier=""):
    return bool(SKKU.search(str(name or "")) or str(identifier or "").rstrip("/").lower() in (ROR,"https://ror.org/"+ROR))

def records(source, raw):
    if raw is None: return []
    if source=="EuropePMC":
        return raw["resultList"]["result"]
    if source=="DataCite":
        return [raw["data"]["attributes"]]
    raise ValueError("Unknown source")

def examine(source, row, raw):
    exact=[r for r in records(source,raw) if doi_norm(r.get("doi"))==row["doi"]]
    if not exact: return "NOT_FOUND_OR_DOI_MISMATCH", []
    evidence=[]
    title_matches=0
    for r in exact:
        titles=[r.get("title")] if source=="EuropePMC" else [t.get("title") for t in r.get("titles",[])]
        if not title_key(row.get("title")) or title_key(row.get("title")) not in {title_key(t) for t in titles}: continue
        title_matches+=1
        if source=="EuropePMC":
            for a in (r.get("authorList") or {}).get("author",[]):
                for aff in (a.get("authorAffiliationDetailsList") or {}).get("authorAffiliation",[]):
                    name=aff.get("affiliation")
                    if explicit(name): evidence.append({"name":a.get("fullName"),"affiliation":name,"pmid":r.get("pmid"),"record_id":r.get("id")})
        else:
            for a in r.get("creators",[]):
                for aff in a.get("affiliation",[]):
                    if isinstance(aff,str): aff={"name":aff}
                    if explicit(aff.get("name"),aff.get("affiliationIdentifier")):
                        evidence.append({"name":a.get("name"),"affiliation":aff})
    if evidence: return "DOI_TITLE_EXPLICIT_AFFILIATION_MATCH",evidence
    if title_matches: return "DOI_TITLE_MATCH_AFFILIATION_NOT_VERIFIED",[]
    return "DOI_MATCH_TITLE_NOT_VERIFIED",[]

def load(path):
    return [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]

def run(baseline,out):
    pubs=load(baseline/"publications.jsonl")
    qc=load(baseline/"crossref/independent_qc.jsonl")
    lookup={r["paper_id"]:r for r in qc}
    if len(lookup)!=len(qc) or len({p["paper_id"] for p in pubs})!=len(pubs) or set(lookup)!={p["paper_id"] for p in pubs}: raise ValueError("Baseline key mismatch")
    todo=[p for p in pubs if lookup[p["paper_id"]]["status"]!="CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH"]
    if len(todo)>25: raise ValueError("Pilot limit exceeded")
    out.mkdir(parents=True,exist_ok=False)
    results=[]; raw_rows=[]
    for p in todo:
        doi=doi_norm(p.get("doi"))
        if not doi:
            results.append({"paper_id":p["paper_id"],"source":"NONE","status":"NO_VALID_DOI"})
            continue
        p=dict(p,doi=doi)
        urls={"EuropePMC":"https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode({"query":'DOI:"'+doi+'"',"format":"json","resultType":"core","pageSize":25}),
              "DataCite":"https://api.datacite.org/dois/"+urllib.parse.quote(doi,safe="/")+"?affiliation=true"}
        for source,url in urls.items():
            entry={"paper_id":p["paper_id"],"doi":doi,"source":source,"source_url":url,"checked_at":dt.datetime.now(dt.timezone.utc).isoformat()}
            try:
                raw=request(url)
                raw_rows.append(dict(entry,response=raw))
                status,evidence=examine(source,p,raw)
                results.append(dict(entry,status=status,affiliation_evidence=evidence))
            except (OSError,ValueError,KeyError,TypeError) as e:
                results.append(dict(entry,status="SOURCE_ERROR",error_type=type(e).__name__))
            time.sleep(1)
    for name, rows in (("raw_fallback.jsonl",raw_rows),("fallback_qc.jsonl",results)):
        with (out/name).open("w",encoding="utf-8") as f:
            for r in rows: f.write(json.dumps(r,ensure_ascii=False)+"\n")
    verified={r["paper_id"] for r in results if r["status"]=="DOI_TITLE_EXPLICIT_AFFILIATION_MATCH"}
    errors=sum(r["status"]=="SOURCE_ERROR" for r in results)
    summary={"baseline_count":len(pubs),"unresolved_input":len(todo),"new_metadata_matches":len(verified),"still_unresolved":len(todo)-len(verified),"source_errors":errors,"status_counts":dict(collections.Counter(r["status"] for r in results)),"promotion":False,"fulltext_reviewed":0}
    (out/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary))
    if errors: raise SystemExit("Source errors; preserve evidence; do not promote")

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--baseline",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args();run(a.baseline,a.out)
