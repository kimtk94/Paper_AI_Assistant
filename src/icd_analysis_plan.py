"""Generate question-specific statistical protocols without inventing inputs.

Power calculations are optional, conditional approximations; they do not
establish dataset eligibility or replace design-specific simulations.
"""
import argparse
import collections
import json
import math
from pathlib import Path
from statistics import NormalDist
from icd_research_triage import DESIGNS

VERSION = "icd-analysis-plan-v1"
PROTOCOLS = {
 "gwas_eas": ("Ancestry-matched genetic association", "Per-allele disease association", "Logistic mixed model or case-control GWAS", ["genotype_qc","ancestry_pcs","relatedness","case_control_definition","imputation_quality","genomewide_multiple_testing"], "gwas_binary"),
 "pqtl_mr": ("Protein exposure to disease outcome", "Genetically proxied protein effect", "Cis-pQTL instrument MR with colocalization", ["instrument_strength","allele_harmonization","pleiotropy","ancestry_ld","sample_overlap","multiple_testing"], "mr"),
 "mr_coloc": ("Shared genetic signal", "Causal effect and shared-signal posterior", "MR and conditional multi-signal colocalization", ["variant_coverage","ld_reference","prior_sensitivity","instrument_strength","sample_overlap"], "mr"),
 "eqtl_tissue": ("Tissue-specific expression and disease", "Gene-expression association in relevant tissue", "Cis-eQTL association and colocalization", ["tissue_match","cell_composition","ancestry","cis_window","multiple_testing"], "qtl"),
 "gwas_single_cell": ("Cell-type genetic enrichment", "Enrichment of disease-associated variants", "LD-aware cell-type annotation enrichment", ["ld_reference","donor_replication","cell_annotation","background_annotation","multiple_testing"], "simulation"),
 "single_cell_spatial": ("Spatial localization of cell states", "Donor-level differential cell-state abundance or expression", "Donor-level pseudobulk and spatial validation", ["donor_count","spatial_resolution","batch_effect","cell_annotation","tissue_matching","multiple_testing"], "simulation"),
 "olink_biomarker": ("Protein biomarker association", "Adjusted protein-disease association", "Adjusted regression with external cohort validation", ["assay_qc","below_detection","batch_effect","confounding","external_validation","multiple_testing"], "regression"),
 "proteomics_metabolomics": ("Integrated molecular pathways", "Cross-omics association in matched participants", "Adjusted multivariate association and pathway analysis", ["sample_alignment","batch_effect","missingness","feature_scaling","multiple_testing"], "simulation"),
 "gwas_eur_eas": ("Cross-ancestry transferability", "Ancestry-specific effect and heterogeneity", "Ancestry-stratified GWAS and heterogeneity meta-analysis", ["phenotype_harmonization","ancestry_ld","allele_harmonization","sample_overlap","heterogeneity"], "simulation"),
 "omics_independent_validation": ("Independent replication of molecular associations", "Replicated effect with compatible direction and scale", "Prespecified independent validation and effect synthesis", ["discovery_lock","phenotype","assay_compatibility","sample_overlap","multiple_testing"], "regression"),
 "biomarker_prognosis": ("Prognostic biomarker", "Adjusted time-to-event association and calibration", "Cox regression with prespecified time horizon", ["event_definition","followup","competing_risk","proportional_hazards","external_validation","calibration"], "survival"),
 "drug_target_mr": ("Genetic support for a drug target", "Cis-genetically proxied target effect", "Cis-MR, colocalization and phenome-wide safety review", ["instrument_strength","pleiotropy","colocalization","sample_overlap","target_direction","multiple_testing"], "mr"),
}
INPUTS = {
 "gwas_binary": ["cases","controls","minor_allele_frequency","target_odds_ratio","imputation_quality","alpha","ancestry"],
 "mr": ["instrument_r2","instrument_strength","exposure_n","outcome_n","outcome_type","case_fraction_if_binary","target_effect","sample_overlap","alpha"],
 "qtl": ["effective_n","minor_allele_frequency","expression_variance","target_effect","covariates","alpha"],
 "simulation": ["donor_or_participant_n","effect_distribution","correlation_structure","missingness","analysis_model","alpha"],
 "regression": ["effective_n","outcome_type","target_effect","variance","covariates","missingness","alpha"],
 "survival": ["events","target_hazard_ratio","exposure_fraction","alpha","target_power","followup","censoring"],
}

def probability(value, name, upper=1.0):
    if type(value) not in (int,float) or not math.isfinite(value) or not 0 < value < upper:
        raise ValueError("invalid "+name)
    return float(value)

def survival_events(alpha, power, hr, fraction):
    """Schoenfeld approximation: binary exposure, PH, independent subjects."""
    a=probability(alpha,"alpha"); p=probability(power,"power")
    f=probability(fraction,"exposure fraction")
    if type(hr) not in (int,float) or not math.isfinite(hr) or hr<=0 or hr==1:
        raise ValueError("invalid hazard ratio")
    if p<=0.5: raise ValueError("power must exceed 0.5")
    z=NormalDist().inv_cdf(1-a/2)+NormalDist().inv_cdf(p)
    return math.ceil(z*z/(f*(1-f)*math.log(hr)**2))

def plan(packet, cohort):
    q=packet["question"]
    objective, estimand, method, checks, family=PROTOCOLS[q]
    data_ready=cohort.get("data_review_complete") is True
    return {"code":packet["code"],"label":packet["label"],"question":q,
      "objective":objective,"estimand_template":estimand,"primary_method":method,
      "required_data_roles":[r["role"] for r in packet["requirements"]],
      "required_method_checks":sorted(set(checks)|set(DESIGNS[q][2])),
      "sensitivity_plan":["prespecify phenotype and exclusions","evaluate missingness and confounding",
                          "check model assumptions","report effect estimates and uncertainty",
                          "apply design-appropriate multiplicity control","independent validation where applicable"],
      "power_family":family,"power_required_inputs":INPUTS[family],
      "power_status":"not_calculated_missing_reviewed_inputs","power_result":None,
      "cohort_data_review_complete":data_ready,
      "status":"protocol_review_required" if data_ready else "hold_data",
      "novelty_validated":False,"analysis_executed":False}

def run(packets, cohorts):
    idx={}
    for r in cohorts:
        k=(r["code"],r["question"])
        if k in idx:raise ValueError("duplicate cohort assessment")
        idx[k]=r
    seen=set();rows=[]
    for p in packets:
        k=(p["code"],p["question"])
        if k in seen:raise ValueError("duplicate research packet")
        seen.add(k);rows.append(plan(p,idx.get(k,{})))
    if set(idx)-seen:raise ValueError("unmatched cohort assessment")
    return {"version":VERSION,"protocols":rows,"summary":{
       "candidate_count":len(rows),"protocol_families":dict(collections.Counter(r["power_family"] for r in rows)),
       "held_for_data":sum(r["status"]=="hold_data" for r in rows),
       "power_calculations_completed":0,"analyses_executed":0,"validated_novelty_claims":0}}

def selftest():
    assert set(PROTOCOLS)==set(DESIGNS)
    assert all(x[-1] in INPUTS for x in PROTOCOLS.values())
    assert 190<=survival_events(.05,.8,1.5,.5)<=192
    assert survival_events(.05,.9,1.5,.5)>survival_events(.05,.8,1.5,.5)
    try:survival_events(.05,.8,1,.5)
    except ValueError:pass
    else:raise AssertionError("null effect accepted")
    p={"code":"J45","label":"Asthma","question":"pqtl_mr","requirements":[{"role":"pqtl"}]}
    r=run([p],[])
    assert r["summary"]["held_for_data"]==1
    assert r["protocols"][0]["power_result"] is None
    assert not r["protocols"][0]["analysis_executed"]
    print("analysis protocol selftest passed")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selftest",action="store_true")
    p.add_argument("--input");p.add_argument("--cohorts");p.add_argument("--output")
    a=p.parse_args()
    if a.selftest:return selftest()
    if not a.input or not a.output:p.error("input and output required")
    packets=json.loads(Path(a.input).read_text(encoding="utf-8"))["review_packets"]
    cohorts=json.loads(Path(a.cohorts).read_text(encoding="utf-8"))["candidates"] if a.cohorts else []
    result=run(packets,cohorts)
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    (out/"analysis_protocols.json").write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(result["summary"]))
if __name__=="__main__":main()
