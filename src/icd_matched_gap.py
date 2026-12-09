"""Exploratory matched publication-gap screening; not a novelty test."""
import argparse
import csv
import json
import math
import statistics
from pathlib import Path

TECH = ("gwas","mr","transcriptomics","proteomics","metabolomics","single_cell","spatial","multiomics")
BASE = ("total","2016_2020","2021_2025")
MIN_PEERS = 3
MAX_PEERS = 10

def number(row,key):
    v=row.get(key)
    try:
        n=float(v)
        return n if math.isfinite(n) and n>=0 else None
    except (TypeError,ValueError):
        return None

def eligible(row, allow_seed):
    valid={"validated"}
    if allow_seed:
        valid.add("seed_candidate")
    return (row.get("mapping_status") in valid
            and str(row.get("non_disease_or_special","")).lower()=="false"
            and number(row,"missing_or_error_queries")==0
            and number(row,"warning_queries")==0
            and all(number(row,k) is not None for k in BASE)
            and number(row,"total")>0 and number(row,"2016_2020")>0
            and number(row,"2021_2025")>0)

def features(row,target):
    total=number(row,"total")
    past=number(row,"2016_2020")
    recent=number(row,"2021_2025")
    clinical=number(row,"tech_clinical_trial")
    # Avoid target technology in matching; clinical trial is a separate proxy.
    return (math.log(total),math.log(recent),math.log(recent/past),
            math.log1p(1000*clinical/total) if clinical is not None and target!="clinical_trial" else None)

def compare(rows,allow_seed=False):
    pool=[r for r in rows if eligible(r,allow_seed)]
    out=[]
    for row in pool:
        for tech in TECH:
            observed=number(row,"tech_"+tech)
            total=number(row,"total")
            if observed is None or observed>total:
                continue
            f=features(row,tech)
            candidates=[]
            for peer in pool:
                if peer["code"]==row["code"] or peer.get("snapshot_date")!=row.get("snapshot_date"):
                    continue
                pt=number(peer,"total")
                pv=number(peer,"tech_"+tech)
                if pv is None or pv>pt:
                    continue
                g=features(peer,tech)
                ds=[abs(a-b) for a,b in zip(f,g) if a is not None and b is not None]
                # Fixed, interpretable calipers: <=2x volume, <=2x recent, <=2x growth ratio.
                if any(d>math.log(2) for d in ds[:3]):
                    continue
                if len(ds)>3 and ds[3]>math.log(3):
                    continue
                distance=math.sqrt(sum(d*d for d in ds)/len(ds))
                candidates.append((distance,peer["code"],pv/pt,peer["chapter"]==row["chapter"]))
            candidates.sort(key=lambda p:(p[0],p[1]))
            peers=candidates[:MAX_PEERS]
            base={"code":row["code"],"label":row["label"],"technology":tech,
                  "mapping_status":row["mapping_status"],"observed":int(observed),
                  "total_publications":int(total),"peer_count":len(peers),
                  "peer_codes":";".join(p[1] for p in peers),"same_chapter_peers":sum(p[3] for p in peers)}
            if len(peers)<MIN_PEERS:
                out.append(base|{"status":"insufficient_peers"})
                continue
            rate=statistics.median(p[2] for p in peers)
            expected=total*rate
            ratio=observed/expected if expected>0 else None
            # Practical screening gate, not statistical significance.
            status="candidate_gap" if expected>=10 and ratio is not None and ratio<=0.25 and sum(p[2]>0 for p in peers)>=MIN_PEERS else "no_screening_gap"
            out.append(base|{"status":status,"peer_median_rate_per_1000":round(rate*1000,4),
                             "expected_peer_scaled":round(expected,3),"observed_expected_ratio":round(ratio,5) if ratio is not None else None,
                             "absolute_shortfall":round(max(0,expected-observed),3),
                             "interpretation":"provisional" if allow_seed else "mapping_validated_screen_only"})
    return out

def selftest():
    def row(code,observed,total=10000,status="seed_candidate"):
        return {"code":code,"label":code,"chapter":"IX","mapping_status":status,
                "non_disease_or_special":"False","missing_or_error_queries":"0","warning_queries":"0",
                "total":str(total),"2016_2020":"1000","2021_2025":"1500",
                "tech_proteomics":str(observed),"tech_clinical_trial":"100","snapshot_date":"2026-12-09"}
    rows=[row("I10",0),row("I11",100),row("I12",90),row("I13",110),row("I14",100,1000000)]
    assert not compare(rows)
    result=compare(rows,True)
    target=next(r for r in result if r["code"]=="I10")
    assert target["status"]=="candidate_gap" and target["peer_count"]==3
    assert target["observed_expected_ratio"]==0
    assert "I14" not in target["peer_codes"]
    rows[1]["warning_queries"]="1"
    assert next(r for r in compare(rows,True) if r["code"]=="I10")["status"]=="insufficient_peers"
    print("matched gap offline selftest passed")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input")
    p.add_argument("--output")
    p.add_argument("--allow-seed",action="store_true")
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:
        selftest()
        return
    if not a.input or not a.output:
        p.error("--input and --output required")
    with open(a.input,encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    if len({r["code"] for r in rows})!=len(rows):
        raise ValueError("duplicate ICD code")
    results=compare(rows,a.allow_seed)
    out=Path(a.output)
    out.mkdir(parents=True,exist_ok=True)
    fields=["code","label","technology","mapping_status","observed","total_publications","peer_count","peer_codes","same_chapter_peers","status","peer_median_rate_per_1000","expected_peer_scaled","observed_expected_ratio","absolute_shortfall","interpretation"]
    with (out/"matched_gaps.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(results)
    summary={"input_codes":len(rows),"eligible_codes":len({r["code"] for r in results}),
             "comparisons":len(results),"candidate_gaps":sum(r["status"]=="candidate_gap" for r in results),
             "insufficient_peers":sum(r["status"]=="insufficient_peers" for r in results),
             "provisional":a.allow_seed,"validated_novelty_claims":0}
    (out/"gap_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))

if __name__=="__main__":
    main()
