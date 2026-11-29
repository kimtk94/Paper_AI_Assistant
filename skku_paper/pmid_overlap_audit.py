"""Audit PubMed date-query overlap with exact PMID sets; no production writes."""
import argparse
from collections import Counter
import datetime as dt
import hashlib
import itertools
import json
from pathlib import Path
import re
import time
import urllib.request
import urllib.parse
from pubmed_population_audit import BASE, query, parse

CAP=9999  # live ESearch warns when retmax=10000; retain strict completeness checks

def fetch(term, limit):
    params=dict(db="pubmed",retmode="json",retmax=limit,retstart=0,term=term,tool="skku_paper_audit")
    req=urllib.request.Request(BASE+"?"+urllib.parse.urlencode(params),headers={"User-Agent":"SKKU-Paper-Audit/1.0"})
    for attempt in range(3):
        time.sleep(0.4)
        try:
            with urllib.request.urlopen(req,timeout=45) as r:
                raw=r.read(2_000_001)
            if len(raw)>2_000_000: raise ValueError("response cap")
            return raw
        except OSError:
            if attempt==2: raise
            time.sleep(2**(attempt+1))

def parse_ids(raw):
    n,translation=parse(raw)
    ids=json.loads(raw)["esearchresult"]["idlist"]
    if n>CAP or len(ids)!=n or len(set(ids))!=n:
        raise ValueError("truncated or duplicate PMID list")
    if any(not isinstance(x,str) or not re.fullmatch(r"[1-9][0-9]*",x) for x in ids):
        raise ValueError("invalid PMID")
    return set(ids),translation

def summarize(annual, blocks, before, after):
    occurrences=Counter(p for ids in annual.values() for p in ids)
    union=set(occurrences)
    block_union=set().union(*blocks.values())
    histogram=Counter(occurrences.values())
    pairwise={f"{a}-{b}":len(annual[a]&annual[b]) for a,b in itertools.combinations(sorted(annual),2)}
    annual_sum=sum(occurrences.values())
    extra=annual_sum-len(union)
    stable=before==after
    consistent=stable and len(union)==before and union==block_union
    return {"annual_counts":{k:len(v) for k,v in annual.items()},
        "block_counts":{k:len(v) for k,v in blocks.items()},
        "annual_sum":annual_sum,"unique_pmids":len(union),
        "duplicate_pmids":sum(n for k,n in histogram.items() if k>1),
        "extra_annual_memberships":extra,"membership_histogram":dict(sorted(histogram.items())),
        "pairwise_overlap":pairwise,"whole_before":before,"whole_after":after,
        "annual_minus_whole":annual_sum-before,"union_minus_whole":len(union)-before,
        "annual_only_vs_blocks":len(union-block_union),"blocks_only_vs_annual":len(block_union-union),
        "count_stable":stable,"status":"OVERLAP_RECONCILED" if consistent else "HOLD_UNRECONCILED",
        "production_promoted":False}

def run(out,end):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","end":end.isoformat(),"source":"PubMed ESearch","requests":[],"production_promoted":False}
    def call(label,start,stop,limit):
        term=query(start,stop)
        raw=fetch(term,limit);name=label+".json"
        (out/name).write_bytes(raw)
        n,tr=parse(raw)
        report["requests"].append({"label":label,"query":term,"translation":tr,"count":n,"sha256":hashlib.sha256(raw).hexdigest(),"raw":name})
        return parse_ids(raw)[0] if limit else n
    try:
        first=dt.date(2020,1,1)
        if end<first or end.year>2030: raise ValueError("unsupported cutoff")
        before=call("whole_before",first,end,0)
        annual={}
        for y in range(2020,end.year+1):
            annual[str(y)]=call("annual_"+str(y),dt.date(y,1,1),min(end,dt.date(y,12,31)),CAP)
        blocks={}
        for y in range(2020,end.year+1,2):
            stop=min(end,dt.date(y+1,12,31))
            key=f"{y}_{stop.year}"
            blocks[key]=call("block_"+key,dt.date(y,1,1),stop,CAP)
        after=call("whole_after",first,end,0)
        report.update(summarize(annual,blocks,before,after))
        all_ids=sorted(set().union(*annual.values()),key=int)
        with (out/"pmid_memberships.tsv").open("w",encoding="utf8") as f:
            f.write("pmid\tsearch_years\n")
            for p in all_ids:
                f.write(p+"\t"+",".join(y for y,ids in annual.items() if p in ids)+"\n")
        report["memberships_sha256"]=hashlib.sha256((out/"pmid_memberships.tsv").read_bytes()).hexdigest()
        report["scope"]="Exact annual and two-year query sets; whole-period count checked twice, no whole-period UID enumeration or record-level date/affiliation verification."
    except Exception as exc:
        report["error"]=type(exc).__name__+": "+str(exc)[:400]
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="OVERLAP_RECONCILED"

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);p.add_argument("--end",type=dt.date.fromisoformat,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.out,a.end) else 1)
