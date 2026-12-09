"""Build an evidence-review queue from question-screening artifacts.

Co-mention counts alone never satisfy novelty, gap, or data-access gates.
"""
import argparse
import csv
import json
from pathlib import Path
from icd_research_triage import DESIGNS, rank

def prepare(rows):
    result=[]
    for r in rows:
        if r["question"] not in DESIGNS:
            raise ValueError("unknown question")
        result.append({"code":r["code"],"label":r["label"],"question":r["question"],
            "screening":{"status":r["status"],"intersection":r["intersection"],
                         "recent_total":r["recent_total"],"snapshot_date":r["snapshot_date"]},
            "evidence":{},"cohorts":[],"method_checks":{},
            "mapping_validated":False,"peer_gap_supported":False,
            "overlapping_prior_study":None,"dataset_access_verified":False,
            "cohort_independence_verified":False})
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument("--counts",required=True);p.add_argument("--output",required=True)
    a=p.parse_args()
    with open(a.counts,encoding="utf-8-sig",newline="") as f:
        rows=prepare(list(csv.DictReader(f)))
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    result=rank(rows)
    (out/"review_queue.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding="utf-8")
    (out/"triage_results.json").write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    assert result["summary"]["review_ready"]==0
    print(json.dumps(result["summary"]))
if __name__=="__main__":main()
