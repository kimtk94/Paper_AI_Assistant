"""Design-level research gap screening; missing evidence is not a gap."""
import json
from icd_study_design import FIELDS
DIMENSIONS={
"exposure":"Exposure","outcome":"Outcome","population":"Population",
"comparator":"Comparator","time":"Temporal","method":"Methodological",
"mediator":"Mechanistic","effect_modifier":"Interaction","validation":"Validation",
"contradiction":"Contradiction","integration":"Integration","clinical":"Clinical"}
def assess(candidate, prior, peers, coverage):
    results=[]
    for field,label in DIMENSIONS.items():
        target=candidate.get(field)
        observed=[r[field] for r in prior if r.get(field) is not None and r.get("design_review_verified") is True]
        comparable=[r for r in peers if r.get("maturity_match_verified") is True and r.get("design_review_verified") is True and r.get(field) is not None]
        supported=any(r[field]==target for r in comparable)
        complete=coverage.get(field)=="reviewed_search_scope"
        if target is None:status="undefined_candidate"
        elif any(v==target for v in observed):status="prior_design_element_found"
        elif not complete or not observed:status="insufficient_evidence"
        elif len(comparable)<3:status="insufficient_peer_evidence"
        elif not supported:status="no_peer_support"
        else:status="provisional_design_gap"
        results.append({"dimension":label,"status":status,"prior_reviewed_elements":len(observed),"matched_peer_elements":len(comparable),"peer_support":supported})
    return {"dimensions":results,"validated_novelty":False,"status":"review_required"}
def selftest():
    c={"outcome":"recurrence"}
    p=[{"outcome":"incidence","design_review_verified":True}]
    peers=[{"outcome":"recurrence","design_review_verified":True,"maturity_match_verified":True} for _ in range(3)]
    get=lambda r:next(d["status"] for d in r["dimensions"] if d["dimension"]=="Outcome")
    assert get(assess(c,p,peers,{}))=="insufficient_evidence"
    assert get(assess(c,p,peers,{"outcome":"reviewed_search_scope"}))=="provisional_design_gap"
    assert get(assess(c,p+[{**c,"design_review_verified":True}],peers,{}))=="prior_design_element_found"
    assert not assess(c,p,peers,{})["validated_novelty"]
    print("design gap selftest passed")
if __name__=="__main__":selftest()
