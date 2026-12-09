"""Precision PubMed counts and peer-sensitivity screening.

Inputs are provisional mapping candidates. The same mapped query is used for
the baseline and technique counts; target technology is never a matching feature.
"""
import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import statistics
from pathlib import Path
from zoneinfo import ZoneInfo
from icd_literature_screen import TECH, esearch, json_write
from icd_baseline_followup import read_json, integer, keyed, write_csv

VERSION="icd-precision-v1"

def queries(row,snapshot):
    d=dt.date.fromisoformat(snapshot)
    if d.year<2026:raise ValueError("requires complete 2021-2025 window")
    base=f'({row["query_base"]})'
    spans={"total":("1800/01/01",d.strftime("%Y/%m/%d")),
           "2016_2020":("2016/01/01","2020/12/31"),
           "2021_2025":("2021/01/01","2025/12/31"),
           "2026_ytd":("2026/01/01",min(d,dt.date(2026,12,31)).strftime("%Y/%m/%d"))}
    out={k:f'{base} AND ("{a}"[Date - Publication] : "{b}"[Date - Publication])' for k,(a,b) in spans.items()}
    for tech,condition in TECH.items():
        out["tech_"+tech]=out["2021_2025"]+f" AND ({condition})"
    return out

def load_plan(path):
    raw=Path(path).read_bytes();p=json.loads(raw)
    if p["version"]!="icd-followup-v1" or p["category_count"]!=len(keyed(p["rows"])):
        raise ValueError("invalid precision plan")
    if any(r["validated"] or r["non_disease_or_special"] for r in p["rows"]):
        raise ValueError("unexpected mapping scope")
    return p,hashlib.sha256(raw).hexdigest()

def allowed():
    n=dt.datetime.now(ZoneInfo("America/New_York"))
    return n.weekday()>=5 or n.hour>=21 or n.hour<5

def batch(a):
    plan,digest=load_plan(a.manifest)
    if not 0<=a.shard<a.shards:raise ValueError("invalid shard")
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    prior={}
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            r=json.loads(line)
            if r["plan_sha256"]!=digest:raise ValueError("checkpoint source mismatch")
            prior[(r["code"],r["metric"],r["query"])]=r
    rows=plan["rows"][a.shard::a.shards];new=errors=0
    with path.open("a",encoding="utf-8") as f:
        for row in rows:
            for metric,query in queries(row,plan["snapshot_date"]).items():
                key=(row["code"],metric,query)
                if prior.get(key,{}).get("status")=="ok":continue
                if not allowed():
                    print(json.dumps({"shard":a.shard,"new_queries":new,"status":"window_closed"}))
                    return 2
                r=esearch(query)
                record={"version":VERSION,"plan_sha256":digest,"code":row["code"],
                    "metric":metric,"query":query,"snapshot_date":plan["snapshot_date"],
                    "retrieved_at":dt.datetime.now(dt.timezone.utc).isoformat(),**r}
                f.write(json.dumps(record,ensure_ascii=False)+"\n");f.flush();new+=1
                errors+=r["status"]=="request_error"
    print(json.dumps({"shard":a.shard,"codes":len(rows),"new_queries":new,"request_errors":errors}))
    return int(bool(errors))

def eligible(r):
    return (r["missing_or_error_queries"]==0 and r["warning_queries"]==0
        and r["consistency"]=="ok" and all(r[k] is not None and r[k]>0 for k in ("total","2016_2020","2021_2025")))

def match(rows):
    pool=[r for r in rows if eligible(r)]
    def feat(r):
        total=r["total"];recent=r["2021_2025"]
        return (math.log(total),math.log(recent),math.log(recent/r["2016_2020"]),
                math.log1p(1000*r["tech_clinical_trial"]/recent))
    features={r["code"]:feat(r) for r in pool}
    out=[]
    for r in pool:
        code=r["code"];recent=r["2021_2025"];peers=[]
        for p in pool:
            if p["code"]==code:continue
            ds=[abs(a-b) for a,b in zip(features[code],features[p["code"]])]
            if any(d>math.log(2) for d in ds[:3]) or ds[3]>math.log(3):continue
            peers.append((math.sqrt(sum(d*d for d in ds)/4),p["code"],p))
        peers.sort(key=lambda x:(x[0],x[1]))
        for tech in (t for t in TECH if t!="clinical_trial"):
            obs=r["tech_"+tech];denom=recent
            for scope in ("global","chapter","block"):
                selected=[p for _,_,p in peers if scope=="global" or (scope=="chapter" and r["chapter"]==p["chapter"])
                          or (scope=="block" and r.get("parent") and r["parent"]==p.get("parent"))][:10]
                rates=[p["tech_"+tech]/p["2021_2025"] for p in selected]
                expected=denom*statistics.median(rates) if len(rates)>=3 else None
                ratio=obs/expected if expected else None
                status="insufficient_peers" if len(rates)<3 else "no_screening_gap"
                if expected is not None and expected>=10 and ratio is not None and ratio<=0.25 and sum(v>0 for v in rates)>=3:
                    status="candidate_gap"
                out.append({"code":code,"label":r["label"],"technology":tech,"scope":scope,
                    "observed":obs,"recent_total":denom,"peer_count":len(selected),
                    "peer_codes":";".join(p["code"] for p in selected),
                    "expected_peer_scaled":round(expected,4) if expected is not None else None,
                    "observed_expected_ratio":round(ratio,5) if ratio is not None else None,
                    "status":status,"validated_novelty":False})
    return out

def aggregate(a):
    plan,digest=load_plan(a.manifest);data={}
    for file in sorted(Path(a.input_dir).rglob("precision-part-*.jsonl")):
        for line in file.read_text(encoding="utf-8").splitlines():
            r=json.loads(line)
            if r["plan_sha256"]!=digest:raise ValueError("mixed plan provenance")
            data[(r["code"],r["metric"],r["query"])]=r
    rows=[];expected=clean=warnings=missing=0
    for row in plan["rows"]:
        values={};ok=warn=absent=0
        for metric,query in queries(row,plan["snapshot_date"]).items():
            r=data.get((row["code"],metric,query),{})
            status=r.get("status");value=integer(r,"count")
            if status=="ok" and value is not None:
                values[metric]=value;ok+=1
            elif status=="query_warning":
                values[metric]=None;warn+=1
            else:
                values[metric]=None;absent+=1
        consistent=not (warn or absent)
        if consistent:
            recent=values["2021_2025"]
            consistent=(values["2016_2020"]+recent+values["2026_ytd"]<=values["total"]
                        and all(values["tech_"+t]<=recent for t in TECH))
        rows.append({k:row.get(k) for k in ("code","label","chapter","parent","mapping_status")}|
                    {"warning_queries":warn,"missing_or_error_queries":absent,
                     "consistency":"ok" if consistent else "hold"}|values)
        expected+=ok+warn+absent;clean+=ok;warnings+=warn;missing+=absent
    gaps=match(rows)
    scoped=collections.defaultdict(dict)
    for g in gaps:scoped[(g["code"],g["technology"])][g["scope"]]=g
    candidates=[]
    for key,scopes in scoped.items():
        if scopes["global"]["status"]!="candidate_gap":continue
        primary=scopes["global"]
        same=scopes["chapter"]["status"];block=scopes["block"]["status"]
        classification=("same_chapter_supported" if same=="candidate_gap" else
                        "cross_chapter_only" if same=="insufficient_peers" else "not_supported_within_chapter")
        candidates.append(primary|{"chapter_status":same,"block_status":block,"sensitivity":classification})
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    keys=["code","label","chapter","parent","mapping_status","warning_queries","missing_or_error_queries","consistency"]
    metrics=["total","2016_2020","2021_2025","2026_ytd"]+["tech_"+t for t in TECH]
    write_csv(out/"precision_counts.csv",rows,keys+metrics)
    fields=["code","label","technology","scope","observed","recent_total","peer_count","peer_codes","expected_peer_scaled","observed_expected_ratio","status","validated_novelty"]
    write_csv(out/"peer_sensitivity.csv",gaps,fields)
    write_csv(out/"precision_gap_candidates.csv",candidates,fields+["chapter_status","block_status","sensitivity"])
    report={"plan_sha256":digest,"input_codes":len(rows),"expected_queries":expected,
            "clean_queries":clean,"warning_queries":warnings,"missing_or_error_queries":missing,
            "consistent_codes":sum(r["consistency"]=="ok" for r in rows),
            "comparison_rows":len(gaps),"global_gap_candidates":len(candidates),
            "same_chapter_supported":sum(c["sensitivity"]=="same_chapter_supported" for c in candidates),
            "validated_novelty_claims":0}
    json_write(out/"precision_summary.json",report);print(json.dumps(report))
    return int(bool(missing or not rows))

def selftest():
    q=queries({"query_base":'"Asthma"[MeSH Terms:noexp]'},"2026-12-09")
    assert len(q)==13 and "2025/12/31" in q["tech_mr"] and "2026/12/09" not in q["tech_mr"]
    rows=[]
    for i in range(4):
        r={"code":f"J4{i}","label":str(i),"chapter":"X","parent":"J40-J47","total":10000,
           "2016_2020":2000,"2021_2025":3000,"warning_queries":0,"missing_or_error_queries":0,"consistency":"ok"}
        r.update({"tech_"+t:100 for t in TECH});r["tech_proteomics"]=1 if i==0 else 100;rows.append(r)
    found=[g for g in match(rows) if g["code"]=="J40" and g["technology"]=="proteomics"]
    assert len(found)==3 and all(g["status"]=="candidate_gap" for g in found)
    rows[1]["warning_queries"]=1
    assert all(g["status"]=="insufficient_peers" for g in match(rows) if g["code"]=="J40")
    print("ICD precision screen selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="cmd",required=True);sub.add_parser("selftest")
    b=sub.add_parser("batch");b.add_argument("--manifest",required=True);b.add_argument("--shard",type=int,required=True);b.add_argument("--shards",type=int,required=True);b.add_argument("--output",required=True)
    a=sub.add_parser("aggregate");a.add_argument("--manifest",required=True);a.add_argument("--input-dir",required=True);a.add_argument("--output",required=True)
    args=p.parse_args()
    if args.cmd=="selftest":selftest()
    elif args.cmd=="batch":raise SystemExit(batch(args))
    else:raise SystemExit(aggregate(args))
