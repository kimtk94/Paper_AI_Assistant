"""Extract candidate design cues without assigning causal roles from co-mentions."""
import re
import json
import argparse
from pathlib import Path

RULES={
"population":{"east_asian":r"\b(East Asian|Korean|Japanese|Chinese|Taiwanese)\b","european":r"\bEuropean (ancestry|descent|population)\b","children":r"\b(children|pediatric|paediatric)\b","adults":r"\badults?\b"},
"exposure_candidate":{"protein":r"\b(protein levels?|plasma proteins?|pQTLs?)\b","gene_expression":r"\b(gene expression|eQTLs?)\b","metabolite":r"\bmetabolites?\b","physical_activity":r"\b(physical activity|exercise)\b","medication":r"\b(drug exposure|medication use)\b"},
"outcome_candidate":{"incidence":r"\b(incident|incidence|new.onset)\b","recurrence":r"\b(recurrence|recurrent|relapse)\b","mortality":r"\b(mortality|death)\b","progression":r"\b(progression|disease worsening)\b","remission":r"\b(remission|reversion)\b"},
"method":{"mr":r"\bMendelian randomi[sz]ation\b","cohort":r"\b(prospective cohort|retrospective cohort|cohort study)\b","gwas":r"\b(GWAS|genome.wide association)\b","colocalization":r"\bcolocali[sz]ation\b","randomized_trial":r"\brandomi[sz]ed (controlled )?trial\b"},
"validation":{"external":r"\b(external validation|independent replication|independent cohort)\b"},
"time":{"followup":r"\b(\d+(?:\.\d+)?)[ -]?(years?|months?|weeks?)\s+(?:of\s+)?follow.up\b"}
}
def extract(record):
    fields=[("title",record.get("title",""))]+[(s.get("label") or "abstract",s.get("text","")) for s in record.get("abstract_sections",[])]
    cues={}
    for field,rules in RULES.items():
        found=[]
        for label,pattern in rules.items():
            for idx,(section,body) in enumerate(fields):
                for m in re.finditer(pattern,body,re.I):
                    found.append({"candidate_id":label,"section":section,"section_index":idx,
                        "start":m.start(),"end":m.end(),"review_status":"unverified_mention"})
        cues[field]=found
    return {"pmid":record.get("pmid"),"doi":record.get("doi"),"cues":cues,
            "canonical":{},"design_review_verified":False,"role_assignment_verified":False,
            "limitations":"Mentions may describe background, exclusion criteria, or other studies; roles require contextual review."}

def selftest():
    r=extract({"pmid":"1","title":"Protein levels and incident stroke in Korean adults",
        "abstract_sections":[{"label":"METHODS","text":"Mendelian randomization and colocalization."}]})
    assert r["cues"]["population"] and r["cues"]["exposure_candidate"] and r["cues"]["outcome_candidate"]
    assert len(r["cues"]["method"])==2 and not r["canonical"] and not r["design_review_verified"]
    assert not extract({"title":"Unrelated"})["cues"]["method"]
    print("design extraction selftest passed")
if __name__=="__main__":selftest()
