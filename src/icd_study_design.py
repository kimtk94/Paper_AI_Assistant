"""PECO-TSMDVN research design registry and structural checks.
Internal schema, not an official reporting guideline. Unknown is not verified.
"""
import argparse
import json
from pathlib import Path

VERSION="1.0"
ROLES=("exposure","outcome","confounder","mediator","effect_modifier","instrument","predictor","selection")
PURPOSES={
    "association":["cross_sectional","cohort","case_control"],
    "causal":["cohort","mr","randomized_trial"],
    "risk":["cohort","case_control"],
    "prognosis":["cohort"],
    "mediation":["cohort","mr","randomized_trial"],
    "interaction":["cohort","case_control","randomized_trial"],
    "mechanism":["experimental","multiomics"],
    "diagnosis":["diagnostic_accuracy"],
    "prediction":["cohort","prediction_validation"],
    "drug_target":["mr","experimental"],
    "replication":["cohort","mr","multiomics","case_control"],
    "population_difference":["cohort","gwas","mr","case_control"]
}
FAMILIES={
    "genetic_variant":"genotype","genetic_liability":"genetic_score",
    "gene_expression":"expression","protein":"abundance","metabolite":"concentration",
    "immune_cell":"cell_fraction","microbiome":"abundance","disease":"phenotype",
    "medication":"dose","physical_activity":"duration_intensity","environment":"dose",
    "anthropometry":"physical_measurement","socioeconomic":"defined_indicator",
    "disease_incidence":"incident_event","progression":"longitudinal_change",
    "remission":"defined_state","recurrence":"recurrent_event","mortality":"time_to_event",
    "complication":"incident_event","treatment_response":"defined_response",
    "laboratory":"measured_value","organ_function":"measured_value",
    "quality_of_life":"validated_scale","molecular_phenotype":"measured_value",
    "pathway_activity":"defined_score"
}
FIELDS=("population","exposure","comparator","outcome","time","study_design","method","data","validation","novelty")
def variable(identifier,family,role,label,definition=None,unit=None,source=None):
    if role not in ROLES or family not in FAMILIES or not identifier or not label:
        raise ValueError("invalid variable")
    return {"id":identifier,"family":family,"role":role,"label":label,
        "definition":definition,"unit":unit,"source":source,"measurement":FAMILIES[family],
        "verification":"unverified"}

def validate(d):
    holds=[]
    if d.get("schema_version")!=VERSION:raise ValueError("schema version")
    for field in FIELDS:
        if field not in d:raise ValueError("missing field "+field)
        if not d[field]:holds.append("missing_"+field)
    purpose=d.get("purpose")
    if purpose not in PURPOSES:raise ValueError("unknown purpose")
    if d["study_design"] not in PURPOSES[purpose]:holds.append("incompatible_design")
    vs=d.get("variables",[])
    by_id={}
    for v in vs:
        if v["id"] in by_id:raise ValueError("duplicate variable id")
        if v["role"] not in ROLES or v["family"] not in FAMILIES:raise ValueError("unknown variable class")
        by_id[v["id"]]=v
        if not v.get("definition") or not v.get("source"):holds.append("undefined_variable:"+v["id"])
    for role in ("exposure","outcome"):
        ids=d[role] or []
        if not isinstance(ids,list):raise ValueError("variable references must be lists")
        for identifier in ids:
            if identifier not in by_id or by_id[identifier]["role"]!=role:holds.append("invalid_"+role+"_reference")
    if set(d["exposure"] or []) & set(d["outcome"] or []):holds.append("same_exposure_outcome")
    if not d.get("estimand"):holds.append("estimand_undefined")
    if d["study_design"]=="mr":
        if not any(v["role"]=="instrument" for v in vs):holds.append("instrument_missing")
        for key in ("relevance","independence","exclusion_restriction","sample_overlap","ancestry_ld"):
            if (d.get("method") or {}).get(key)!="verified":holds.append("mr_"+key+"_unverified")
    if purpose in ("causal","mediation","risk","prognosis") and not (d.get("time") or {}).get("ordering_defined"):
        holds.append("temporal_order_unverified")
    if not (d.get("data") or {}).get("access_verified"):holds.append("data_access_unverified")
    if not (d.get("novelty") or {}).get("review_verified"):holds.append("novelty_unverified")
    if not (d.get("validation") or {}).get("independence_verified"):holds.append("replication_unverified")
    return {"status":"hold" if holds else "structural_review_ready","holds":sorted(set(holds)),
        "causal_claim_validated":False,"novelty_claim_validated":False}

def template(code,label,purpose="causal",design="mr"):
    if purpose not in PURPOSES or design not in PURPOSES[purpose]:raise ValueError("incompatible template")
    e=variable("E1","protein","exposure","Specific protein to be selected")
    o=variable("O1","disease_incidence","outcome",label+" incidence")
    return {"schema_version":VERSION,"icd":code,"purpose":purpose,
        "population":None,"exposure":["E1"],"comparator":None,"outcome":["O1"],
        "time":{},"study_design":design,"method":{},"data":{},"validation":{},"novelty":{},
        "estimand":None,"variables":[e,o],"status":"hypothesis_only"}

def selftest():
    d=template("I63","Cerebral infarction")
    r=validate(d)
    assert r["status"]=="hold" and "instrument_missing" in r["holds"]
    assert not r["novelty_claim_validated"]
    d["outcome"]=["E1"]
    assert "same_exposure_outcome" in validate(d)["holds"]
    assert len(ROLES)==8 and len(FAMILIES)==24 and len(PURPOSES)==12
    print("study design schema selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--selftest",action="store_true");p.add_argument("--output")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not a.output:p.error("--output required")
        d=template("I63","Cerebral infarction")
        Path(a.output).write_text(json.dumps({"registry":{"roles":ROLES,"families":FAMILIES,"purposes":PURPOSES},"template":d,"validation":validate(d)},indent=2),encoding="utf-8")
