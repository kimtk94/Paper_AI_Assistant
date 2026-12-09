"""Prior-literature review packets; keyword overlap is not a novelty verdict."""
import argparse
import collections
import csv
import hashlib
import json
import re
from pathlib import Path
from icd_question_counts import QUESTIONS
from icd_literature_screen import PILOT
from icd_research_triage import DESIGNS

def plan(rows):
    tasks=[]
    for row in rows:
        code=row["code"];question=row["question"]
        if code not in PILOT or question not in QUESTIONS:
            raise ValueError("unreviewed query scope")
        base="("+PILOT[code]+")"
        terms=QUESTIONS[question]
        focused=base+" AND "+" AND ".join("("+t+")" for t in terms)
        broad=base+" AND ("+" OR ".join("("+t+")" for t in terms)+")"
        tasks.append({"code":code,"question":question,"label":row["label"],
            "design":DESIGNS[question][1],"queries":{"focused":focused,"broad":broad},
            "query_sha256":hashlib.sha256((focused+"\n"+broad).encode()).hexdigest(),
            "date_scope":"all publication years","review_status":"pending",
            "overlapping_prior_study":None})
    if len({(r["code"],r["question"]) for r in tasks})!=len(tasks):
        raise ValueError("duplicate task")
    return tasks

def identifiers(record):
    pmid=str(record.get("pmid") or "").strip()
    doi=str(record.get("doi") or "").strip().lower()
    doi=re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)","",doi)
    return {k for k in ("pmid:"+pmid if pmid.isdigit() else "",
        "doi:"+doi if doi.startswith("10.") and "/" in doi else "") if k}

def deduplicate(records):
    groups=[]
    for r in records:
        ids=identifiers(r)
        if not ids:continue
        matches=[g for g in groups if ids & g["identifiers"]]
        combined={"identifiers":set(ids),"records":[r]}
        for g in matches:
            combined["identifiers"].update(g["identifiers"])
            combined["records"].extend(g["records"])
            groups.remove(g)
        groups.append(combined)
    return [{"identifiers":sorted(g["identifiers"]),"records":g["records"]} for g in groups]

def packet(task,records):
    groups=deduplicate(records)
    return {"code":task["code"],"question":task["question"],
        "query_sha256":task["query_sha256"],"unique_papers":len(groups),
        "papers":[dict(g,review_fields={"phenotype":None,"population":None,
          "exposure":None,"outcome":None,"method":None,"cohort":None,
          "limitations":None,"overlap_decision":None}) for g in groups],
        "review_status":"manual_review_required","overlapping_prior_study":None,
        "validated_novelty":False}

def selftest():
    tasks=plan([{"code":"J45","label":"Asthma","question":"pqtl_mr"}])
    assert "AND" in tasks[0]["queries"]["focused"]
    assert " OR " in tasks[0]["queries"]["broad"]
    assert "[Date - Publication]" not in tasks[0]["queries"]["focused"]
    records=[{"pmid":"1"},{"doi":"https://doi.org/10.1234/abc"},
             {"pmid":"1","doi":"10.1234/ABC"},{"pmid":"2"}]
    p=packet(tasks[0],records)
    assert p["unique_papers"]==2
    assert p["overlapping_prior_study"] is None
    assert packet(tasks[0],[])["validated_novelty"] is False
    print("literature evidence selftest passed")

def main():
    p=argparse.ArgumentParser();p.add_argument("--selftest",action="store_true")
    p.add_argument("--counts");p.add_argument("--output")
    a=p.parse_args()
    if a.selftest:return selftest()
    if not a.counts or not a.output:p.error("counts and output required")
    with open(a.counts,encoding="utf-8-sig") as f:tasks=plan(list(csv.DictReader(f)))
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    (out/"literature_review_plan.json").write_text(json.dumps(tasks,indent=2,ensure_ascii=False),encoding="utf-8")
    print(json.dumps({"candidates":len(tasks),"planned_queries":2*len(tasks),"validated_novelty":0}))
if __name__=="__main__":main()
