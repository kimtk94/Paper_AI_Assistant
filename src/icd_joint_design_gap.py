"""Conservative joint-design gap comparison using canonical, reviewed elements."""
from collections import defaultdict
import json

CORE=("exposure","outcome","population","method")
def signature(row,fields=CORE):
    elements=[]
    for field in fields:
        v=row.get("canonical",{}).get(field)
        if not isinstance(v,str) or not v.strip():return None
        elements.append(v.strip())
    return tuple(elements)

def compare(candidate,prior,peers,coverage,fields=CORE):
    if len(set(fields))!=len(fields) or not set(CORE).issubset(fields):
        raise ValueError("joint comparison must include core design elements")
    target=signature(candidate,fields)
    def eligible(row,peer=False):
        return (row.get("design_review_verified") is True and
                bool(row.get("study_id")) and bool(row.get("disease_id")) and
                signature(row,fields) is not None and
                (not peer or row.get("maturity_match_verified") is True))
    disease=candidate.get("disease_id")
    local=[r for r in prior if eligible(r) and r["disease_id"]==disease]
    others=[r for r in peers if eligible(r,True) and r["disease_id"]!=disease]
    exact={r["study_id"] for r in local if signature(r,fields)==target}
    peer_diseases={r["disease_id"] for r in others}
    supporting={r["disease_id"] for r in others if signature(r,fields)==target}
    near=[]
    for r in local:
        s=signature(r,fields)
        if target is None:continue
        diffs=[k for k,a,b in zip(fields,target,s) if a!=b]
        near.append({"study_id":r["study_id"],"different_fields":diffs,
                     "matched_fields":len(fields)-len(diffs)})
    near.sort(key=lambda r:(-r["matched_fields"],r["study_id"]))
    coverage_ok=(coverage.get("reviewed_search_scope") is True and
                 coverage.get("canonical_mapping_verified") is True and
                 coverage.get("unresolved_relevant_records")==0 and
                 coverage.get("disease_id")==disease and
                 coverage.get("candidate_signature")==list(target or ()) and
                 bool(coverage.get("search_protocol_id")))
    if not disease or target is None:status="undefined_candidate"
    elif exact:status="prior_joint_design_found"
    elif not coverage_ok or not local:status="insufficient_local_evidence"
    elif len(peer_diseases)<3:status="insufficient_distinct_peers"
    elif not supporting:status="no_peer_joint_design_support"
    else:status="provisional_joint_design_gap"
    return {"status":status,"fields":list(fields),"candidate_signature":target,
            "matching_prior_study_ids":sorted(exact),
            "distinct_reviewed_peer_diseases":len(peer_diseases),
            "supporting_peer_diseases":sorted(supporting),
            "nearest_prior_designs":near[:20],
            "validated_novelty":False}

def selftest():
    c={"disease_id":"I63","canonical":dict(zip(CORE,("protein:X","recurrence","EAS","MR")))}
    base={"disease_id":"I63","study_id":"p1","design_review_verified":True,
          "canonical":dict(c["canonical"],outcome="incidence")}
    peers=[dict(base,disease_id=k,study_id=k,canonical=c["canonical"],maturity_match_verified=True)
           for k in ("I21","I50","I48")]
    cov={"reviewed_search_scope":True,"canonical_mapping_verified":True,
         "unresolved_relevant_records":0,"disease_id":"I63",
         "candidate_signature":list(signature(c)),"search_protocol_id":"fixture"}
    assert compare(c,[base],peers,cov)["status"]=="provisional_joint_design_gap"
    assert compare(c,[base],peers[:1]*3,cov)["status"]=="insufficient_distinct_peers"
    assert compare(c,[base],peers,{})["status"]=="insufficient_local_evidence"
    assert compare(c,[dict(base,canonical=c["canonical"])],[],{})["status"]=="prior_joint_design_found"
    # Separate papers containing each element do not establish the joint design.
    assert not compare(c,[base],peers,cov)["validated_novelty"]
    assert compare(c,[base],peers,dict(cov,unresolved_relevant_records=1))["status"]=="insufficient_local_evidence"
    print("joint design gap selftest passed")
if __name__=="__main__":selftest()
