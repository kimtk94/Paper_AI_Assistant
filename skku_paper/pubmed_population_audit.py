"""Separate PubMed affiliation-query counts, never a merged population."""
import argparse
import datetime as dt
import hashlib
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
AFF = '("Sungkyunkwan University"[Affiliation] OR "Sung Kyun Kwan University"[Affiliation])'

def query(start, end):
    return f'{AFF} AND ("{start:%Y/%m/%d}"[Date - Publication] : "{end:%Y/%m/%d}"[Date - Publication])'

def parse(raw):
    d = json.loads(raw)
    if "error" in d or "ERROR" in d:
        raise ValueError("API error")
    r = d["esearchresult"]
    if r.get("errorlist") or r.get("warninglist"):
        raise ValueError("query warning/error: " + str(r.get("errorlist") or r.get("warninglist")))
    n = int(r["count"])
    if n < 0:
        raise ValueError("negative count")
    return n, r["querytranslation"]

def fetch(term):
    params = dict(db="pubmed", retmode="json", retmax=0, term=term, tool="skku_paper_audit")
    req = urllib.request.Request(BASE + "?" + urllib.parse.urlencode(params), headers={"User-Agent":"SKKU-Paper-Audit/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=45) as response:
                raw = response.read(2_000_001)
                if len(raw) > 2_000_000:
                    raise ValueError("response too large")
                return raw
        except (OSError, TimeoutError):
            if attempt == 2:
                raise
            time.sleep(2 ** (attempt + 1))

def run(out, end):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    report = {"source":"PubMed ESearch", "scope":"explicit affiliation search; not independently verified SKKU papers", "start":"2020-01-01", "end":end.isoformat(), "status":"HOLD", "years":[], "production_promoted":False}
    try:
        if end < dt.date(2020,1,1):
            raise ValueError("invalid date range")
        for year in range(2020, end.year + 1):
            start = dt.date(year,1,1)
            stop = min(end,dt.date(year,12,31))
            term = query(start,stop)
            raw = fetch(term)
            name = f"{year}.json"
            (out/name).write_bytes(raw)
            count, translation = parse(raw)
            report["years"].append({"year":year,"count":count,"query":term,"translation":translation,"raw":name,"sha256":hashlib.sha256(raw).hexdigest()})
            time.sleep(0.4)
        raw = fetch(query(dt.date(2020,1,1),end))
        (out/"whole_range.json").write_bytes(raw)
        count, translation = parse(raw)
        report.update(whole_range_count=count, whole_range_translation=translation, whole_range_sha256=hashlib.sha256(raw).hexdigest(), annual_sum=sum(row["count"] for row in report["years"]))
        report["annual_minus_whole"] = report["annual_sum"]-count
        report["status"] = "COUNTS_COMPLETE_SOURCE_SPECIFIC"
    except Exception as exc:
        report["error"] = type(exc).__name__+": "+str(exc)[:400]
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    print(json.dumps(report))
    return report["status"] == "COUNTS_COMPLETE_SOURCE_SPECIFIC"

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",required=True)
    p.add_argument("--end",type=dt.date.fromisoformat,required=True)
    a=p.parse_args()
    raise SystemExit(0 if run(a.out,a.end) else 1)
