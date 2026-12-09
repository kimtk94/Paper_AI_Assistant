"""Evidence-gated research question triage. Scores prioritize review, not novelty proof."""
import argparse
import collections
import json
from pathlib import Path

WEIGHTS={"gap":25,"novelty":25,"data":20,"method":15,"replication":10,"value":5}
DESIGNS={
"gwas_eas":("East Asian genetic association","GWAS",["ancestry","phenotype","sample_size","multiple_testing"]),
"pqtl_mr":("Protein causal hypothesis","MR",["instrument_strength","pleiotropy","colocalization","sample_overlap"]),
"mr_coloc":("Shared causal variant assessment","MR/colocalization",["instrument_strength","ld_reference","colocalization","sample_overlap"]),
"eqtl_tissue":("Tissue-specific expression association","eQTL",["tissue_match","ancestry","multiple_testing"]),
"gwas_single_cell":("Cell-type genetic enrichment","GWAS/scRNA",["ld_reference","cell_annotation","multiple_testing"]),
"single_cell_spatial":("Spatial validation of cell states","Spatial/scRNA",["donor_replication","batch_effect","cell_annotation"]),
"olink_biomarker":("Protein biomarker assessment","Proteomics",["assay_qc","confounding","external_validation"]),
"proteomics_metabolomics":("Cross-omics pathway association","Multiomics",["sample_alignment","batch_effect","multiple_testing"]),
"gwas_eur_eas":("Cross-ancestry genetic comparison","GWAS",["ancestry","phenotype","ld_reference","sample_overlap"]),
"omics_independent_validation":("Independent omics replication","Omics",["external_validation","sample_overlap","phenotype"]),
"biomarker_prognosis":("Prognostic biomarker assessment","Prognosis",["followup","confounding","calibration","external_validation"]),
"drug_target_mr":("Genetic support for drug target","MR",["instrument_strength","pleiotropy","colocalization","sample_overlap"]),
}
def assess(row):
    question=row["question"]
    title,design,checks=DESIGNS[question]
    evidence=row.get("evidence",{})
    scores={};holds=[]
    for domain,weight in WEIGHTS.items():
        e=evidence.get(domain,{})
        value=e.get("rating")
        refs=e.get("references",[])
        if e.get("review_status")!="verified" or not refs or type(value) not in (int,float) or not 0<=value<=1:
            scores[domain]=None
            holds.append("unverified_"+domain)
        else:scores[domain]=round(weight*value,2)
    if row.get("mapping_validated") is not True:holds.append("mapping_unverified")
    if row.get("peer_gap_supported") is not True:holds.append("peer_gap_unverified")
    if row.get("overlapping_prior_study") is not False:holds.append("prior_overlap_unresolved")
    if row.get("dataset_access_verified") is not True:holds.append("dataset_access_unverified")
    cohorts=row.get("cohorts",[])
    usable=[c for c in cohorts if c.get("access_verified") is True and c.get("phenotype_verified") is True and c.get("participant_group")]
    groups={c["participant_group"] for c in usable}
    if len(groups)<2 or row.get("cohort_independence_verified") is not True:holds.append("independent_replication_unverified")
    verified=row.get("method_checks",{})
    for check in checks:
        if verified.get(check)!="pass":holds.append("method_"+check)
    known=sum(v for v in scores.values() if v is not None)
    coverage=sum(WEIGHTS[k] for k,v in scores.items() if v is not None)
    return {"code":row["code"],"label":row["label"],"question":question,
        "hypothesis":title+": "+row["label"],"design":design,
        "score_components":scores,"known_points":known,"evidence_coverage":coverage,
        "final_score":known if not holds else None,"status":"review_ready" if not holds else "hold",
        "holds":holds,"verified_cohort_groups":len(groups),"novelty_claim_validated":False}
def rank(rows):
    seen=set();results=[]
    for row in rows:
        key=(row["code"],row["question"])
        if key in seen:raise ValueError("duplicate candidate")
        seen.add(key);results.append(assess(row))
    ready=sorted([r for r in results if r["status"]=="review_ready"],key=lambda r:(-r["final_score"],r["code"],r["question"]))
    return {"candidates":results,"top_100_review_ready":ready[:100],
        "summary":{"candidate_count":len(results),"review_ready":len(ready),"held":len(results)-len(ready),
        "hold_reasons":dict(collections.Counter(h for r in results for h in r["holds"])),"validated_novelty_claims":0}}
def selftest():
    row={"code":"J45","label":"Asthma","question":"pqtl_mr"}
    a=assess(row);assert a["status"]=="hold" and a["final_score"] is None and a["known_points"]==0
    assert "method_colocalization" in a["holds"]
    row.update(mapping_validated=True,peer_gap_supported=True,overlapping_prior_study=False,
        dataset_access_verified=True,cohort_independence_verified=True,
        cohorts=[{"participant_group":x,"access_verified":True,"phenotype_verified":True} for x in ("A","B")],
        evidence={k:{"rating":1,"review_status":"verified","references":["fixture"]} for k in WEIGHTS},
        method_checks={k:"pass" for k in DESIGNS["pqtl_mr"][2]})
    assert assess(row)["final_score"]==100
    row["cohorts"][1]["participant_group"]="A"
    assert assess(row)["final_score"] is None
    assert len(DESIGNS)==12
    print("research triage selftest passed")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--selftest",action="store_true");p.add_argument("--input");p.add_argument("--output")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not a.input or not a.output:p.error("input and output required")
        result=rank(json.loads(Path(a.input).read_text(encoding="utf-8")))
        Path(a.output).write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(result["summary"]))
