"""Independent Europe PMC search-engine screening of ICD categories.

Do not replace PubMed counts or treat a phrase miss as biological absence.
SRC:MED uses a shared underlying corpus; agreement is search-engine
concordance, not independent literature replication. FIRST_PDATE semantics
also differ from PubMed Date - Publication.
"""
import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from icd_literature_screen import PILOT, json_write
from icd_baseline_followup import keyed, read_json, read_csv, write_csv, integer

URL="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
VERSION="icd-epmc-screen-v1"
METRICS=("total","2016_2020","2021_2025","2026_ytd")

def phrase(s):
    s=" ".join(re.sub(r'["\\\[\]()]'," ",s).split())
    if not s:raise ValueError("empty phrase")
    return 'TITLE_ABS:"'+s+'"'

def plan(manifest,baseline,scope,corpus):
    rows=keyed(manifest["rows"]);base=keyed(baseline)
    if set(rows)!=set(base) or len(rows)!=manifest["category_count"]:raise ValueError("inventory mismatch")
    if any(r["snapshot_date"]!=manifest["snapshot_date"] for r in baseline):raise ValueError("snapshot mismatch")
    result=[]
    for code,row in rows.items():
        b=base[code]
        if b["label"]!=row["label"] or b["chapter"]!=row["chapter"]:raise ValueError("scope mismatch")
        missing=integer(b,"missing_or_error_queries")
        if missing is None:raise ValueError("missing baseline audit metric")
        if scope=="priority" and not missing and code not in PILOT:continue
        if scope=="disease" and row["non_disease_or_special"]:continue
        terms=[row["label"]]
        if code in PILOT:
            # Preserve curated title/abstract phrases, but do not translate MeSH
            # expansion silently into a different engine's ontology semantics.
            terms.extend(a or z for a,z in re.findall(r'(?:"([^"]+)"|([A-Za-z0-9_-]+))\[tiab\]',PILOT[code]))
        clauses=sorted({phrase(t) for t in terms})
        query="("+" OR ".join(clauses)+")"
        if corpus=="med":query="SRC:MED AND "+query
        result.append({k:row[k] for k in ("code","label","chapter","non_disease_or_special")}|
            {"query_base":query,"query_basis":"seed_title_abstract" if code in PILOT else "icd_label_title_abstract",
             "pubmed_missing_queries":missing,"pubmed_counts":{k:integer(b,k) for k in METRICS},
             "pubmed_warning_queries":integer(b,"warning_queries")})
    result.sort(key=lambda r:(r["pubmed_missing_queries"]==0,r["code"]))
    return {"version":VERSION,"source":"Europe PMC","corpus":corpus,"scope":scope,
            "icd_source_sha256":manifest["source_sha256"],"snapshot_date":manifest["snapshot_date"],
            "inventory_codes":len(rows),"category_count":len(result),"rows":result,
            "date_field":"FIRST_PDATE","synonym_expansion":False}

def queries(row,date):
    dt.date.fromisoformat(date)
    if not date.startswith("2026-"):raise ValueError("fixed 2026 study period required")
    spans={"total":("1800-01-01",date),"2016_2020":("2016-01-01","2020-12-31"),
           "2021_2025":("2021-01-01","2025-12-31"),"2026_ytd":("2026-01-01",date)}
    return {k:f'({row["query_base"]}) AND FIRST_PDATE:[{a} TO {b}]' for k,(a,b) in spans.items()}

def fetch(q):
    params={"query":q,"format":"json","resultType":"idlist","pageSize":"1","synonym":"false"}
    url=URL+"?"+urllib.parse.urlencode(params)
    error=""
    for attempt in range(3):
        # Single active shard globally; conservative throughput, no parallel IPs.
        time.sleep(2.5)
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"ICDResearchEvidence/1.0","Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=45) as response:
                raw=response.read(1_000_001)
            if len(raw)>1_000_000:raise ValueError("oversized response")
            data=json.loads(raw);count=data["hitCount"]
            if not isinstance(count,int) or isinstance(count,bool) or count<0:raise ValueError("invalid hit count")
            if data.get("error") or data.get("errors"):raise ValueError("API error payload")
            return {"status":"ok","count":count,"api_version":data.get("version"),"request":data.get("request",{}),
                    "response_sha256":hashlib.sha256(raw).hexdigest()}
        except urllib.error.HTTPError as e:
            error=str(e)
            if e.code in (401,403,429,503):
                # Honor overload/access signals rather than continuing through a cap.
                return {"status":"rate_or_access_stop","count":None,"error":error,
                        "retry_after":e.headers.get("Retry-After")}
            if e.code not in (408,500,502,504):break
        except (OSError,ValueError,KeyError,TypeError) as e:error=str(e)
        if attempt<2:time.sleep(4*2**attempt)
    return {"status":"request_error","count":None,"error":error}

def load(path):
    raw=Path(path).read_bytes();p=json.loads(raw)
    if p["version"]!=VERSION or p["category_count"]!=len(keyed(p["rows"])):raise ValueError("invalid manifest")
    return p,hashlib.sha256(raw).hexdigest()

def batch(a):
    p,digest=load(a.manifest)
    if not 0<=a.shard<a.shards:raise ValueError("invalid shard")
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    old={}
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            r=json.loads(line)
            if r["plan_sha256"]!=digest:raise ValueError("checkpoint mismatch")
            old[(r["code"],r["metric"],r["query"])]=r
    completed=sum(r.get("status")=="ok" for r in old.values())
    expected=4*len(p["rows"][a.shard::a.shards])
    print(json.dumps({"shard":a.shard,"restored_ok":completed,"expected_queries":expected}),flush=True)
    n=errors=0
    with path.open("a",encoding="utf-8") as f:
        for row in p["rows"][a.shard::a.shards]:
            for metric,q in queries(row,p["snapshot_date"]).items():
                key=(row["code"],metric,q)
                if old.get(key,{}).get("status")=="ok":continue
                r=fetch(q)
                record={"version":VERSION,"plan_sha256":digest,"code":row["code"],"metric":metric,
                        "query":q,"retrieved_at":dt.datetime.now(dt.timezone.utc).isoformat(),**r}
                f.write(json.dumps(record,ensure_ascii=False)+"\n");f.flush();n+=1
                errors+=r["status"]!="ok"
                completed+=r["status"]=="ok"
                if n%20==0:
                    print(json.dumps({"shard":a.shard,"ok_queries":completed,"expected_queries":expected,"new_queries":n}),flush=True)
                if r["status"]=="rate_or_access_stop":
                    print(json.dumps({"shard":a.shard,"new_queries":n,"stop":r}))
                    return 2
                if errors>=3:
                    print(json.dumps({"shard":a.shard,"new_queries":n,"stop":"repeated_error"}))
                    return 2
    print(json.dumps({"shard":a.shard,"new_queries":n,"errors":errors}))
    return int(bool(errors))

def aggregate(a):
    p,digest=load(a.manifest);records={}
    expected={(r["code"],k,q) for r in p["rows"] for k,q in queries(r,p["snapshot_date"]).items()}
    for path in sorted(Path(a.parts).rglob("epmc-part-*.jsonl")):
        for line in path.read_text(encoding="utf-8").splitlines():
            r=json.loads(line);k=(r["code"],r["metric"],r["query"])
            if r["plan_sha256"]!=digest or k not in expected:raise ValueError("mixed/unplanned record")
            records[k]=r
    rows=[];clean=0;complete=0;states=collections.Counter()
    for row in p["rows"]:
        values={};status={}
        for k,q in queries(row,p["snapshot_date"]).items():
            r=records.get((row["code"],k,q),{})
            s=r.get("status","missing");v=r.get("count") if s=="ok" else None
            if s=="ok" and (not isinstance(v,int) or isinstance(v,bool) or v<0):raise ValueError("invalid stored count")
            values[k]=v;status[k]=s;states[s]+=1;clean+=s=="ok"
        all_ok=all(s=="ok" for s in status.values());complete+=all_ok
        consistency=("incomplete" if not all_ok else "ok" if sum(values[k] for k in METRICS[1:])<=values["total"] else "hold")
        rows.append({k:row[k] for k in ("code","label","chapter","non_disease_or_special","query_basis","pubmed_missing_queries","pubmed_warning_queries")}|
            {"epmc_status":consistency,"corpus":p["corpus"]}|
            {"epmc_"+k:v for k,v in values.items()}|
            {"pubmed_"+k:v for k,v in row["pubmed_counts"].items()})
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    fields=["code","label","chapter","non_disease_or_special","query_basis","pubmed_missing_queries","pubmed_warning_queries","epmc_status","corpus"]+["epmc_"+k for k in METRICS]+["pubmed_"+k for k in METRICS]
    write_csv(out/"epmc_pubmed_side_by_side.csv",rows,fields)
    summary={"version":VERSION,"plan_sha256":digest,"corpus":p["corpus"],"scope":p["scope"],
        "snapshot_date":p["snapshot_date"],"target_codes":len(rows),"expected_queries":len(expected),
        "ok_queries":clean,"query_status":dict(states),"complete_codes":complete,
        "consistent_codes":sum(r["epmc_status"]=="ok" for r in rows),
        "pubmed_replacement_records":0,"validated_mappings":0,"validated_novelty_claims":0,
        "note":"Separate engine counts; shared MED corpus is not independent evidence. Zeros require scope and synonym review."}
    json_write(out/"epmc_summary.json",summary);print(json.dumps(summary))
    return int(clean!=len(expected) or not rows)

def selftest():
    r={"code":"J45","label":"Asthma","chapter":"X","non_disease_or_special":False}
    m={"rows":[r],"category_count":1,"source_sha256":"fixture","snapshot_date":"2026-12-09"}
    b=[dict(r,snapshot_date="2026-12-09",missing_or_error_queries="4",warning_queries="0")]
    p=plan(m,b,"priority","med");q=queries(p["rows"][0],p["snapshot_date"])
    assert len(q)==4 and "SRC:MED" in q["total"] and "FIRST_PDATE" in q["2026_ytd"]
    assert p["rows"][0]["pubmed_counts"]["total"] is None
    assert "2025-12-31" in q["2021_2025"] and "2026-12-09" in q["total"]
    assert "SRC:MED" not in plan(m,b,"all","all")["rows"][0]["query_base"]
    print("Europe PMC offline selftest passed")

def smoke():
    pos=fetch('SRC:MED AND TITLE_ABS:"asthma" AND FIRST_PDATE:[2021-01-01 TO 2025-12-31]')
    if pos["status"]!="ok" or pos["count"]<100:raise RuntimeError(json.dumps(pos))
    neg=fetch('SRC:MED AND TITLE_ABS:"zzqvqxnonexistentterm928415"')
    if neg["status"]!="ok" or neg["count"]!=0:raise RuntimeError(json.dumps(neg))
    print(json.dumps({"positive_control_count":pos["count"],"negative_control_count":neg["count"]}))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="cmd",required=True)
    sub.add_parser("selftest");sub.add_parser("smoke")
    x=sub.add_parser("prepare");x.add_argument("--manifest",required=True);x.add_argument("--baseline",required=True);x.add_argument("--output",required=True)
    x.add_argument("--scope",choices=("priority","disease","all"),default="priority");x.add_argument("--corpus",choices=("med","all"),default="med")
    b=sub.add_parser("batch");b.add_argument("--manifest",required=True);b.add_argument("--shard",type=int,required=True);b.add_argument("--shards",type=int,required=True);b.add_argument("--output",required=True)
    c=sub.add_parser("aggregate");c.add_argument("--manifest",required=True);c.add_argument("--parts",required=True);c.add_argument("--output",required=True)
    a=p.parse_args()
    if a.cmd=="selftest":selftest()
    elif a.cmd=="smoke":smoke()
    elif a.cmd=="prepare":
        m=plan(read_json(a.manifest),read_csv(a.baseline),a.scope,a.corpus);json_write(a.output,m)
        print(json.dumps({"scope":m["scope"],"target_codes":m["category_count"],"queries":4*m["category_count"],"corpus":m["corpus"]}))
    elif a.cmd=="batch":raise SystemExit(batch(a))
    else:raise SystemExit(aggregate(a))
