"""Prepare the next ICD analysis stage from baseline and ontology artifacts.

Baseline title-query counts are provisional. They may suggest comparison pools
but are not evidence of research maturity or novelty. This module never requests
PubMed, and does not promote any mapping to validated.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
from icd_literature_screen import PILOT, TECH, json_write

def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def read_csv(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def one(root,name):
    matches=list(Path(root).rglob(name))
    if len(matches)!=1:raise ValueError(f"{name}: expected one file, found {len(matches)}")
    return matches[0]

def keyed(rows):
    by={r["code"]:r for r in rows}
    if len(by)!=len(rows):raise ValueError("duplicate ICD category")
    return by

def integer(row,key):
    try:
        n=int(row.get(key,""))
        return n if n>=0 else None
    except (ValueError,TypeError):return None

def maturity(row):
    if integer(row,"warning_queries")!=0 or integer(row,"missing_or_error_queries")!=0:return None
    vals=[integer(row,k) for k in ("total","2016_2020","2021_2025")]
    if any(n is None or n<=0 for n in vals):return None
    total,past,recent=vals
    if past+recent>total:return None
    return (math.log(total),math.log(recent),math.log(recent/past))

def phrase(label,field):
    if not label or any(c in label for c in '"[]\r\n'):raise ValueError("unsafe query label")
    return f'"{label}"[{field}]'

def candidate(row,lex,ont):
    if row["non_disease_or_special"]:return None,"special_scope_review"
    if ont["status"] in ("ontology_ambiguous","ontology_lexical_conflict","lexical_scope_review"):
        return None,"scope_or_conflict_review"
    if ont["status"] in ("concordant_candidate","lexical_only_candidate") and lex["status"]=="exact_lexical_candidate":
        hits=lex["mesh_candidates"]
        if len(hits)!=1:return None,"scope_or_conflict_review"
        h=hits[0];name=h["mesh_label"]
        terms=sorted({row["label"],name},key=lambda x:(x.casefold(),x))
        try:query=" OR ".join([phrase(name,"MeSH Terms:noexp")]+[phrase(t,"tiab") for t in terms])
        except ValueError:return None,"scope_or_conflict_review"
        return dict(row,query_base=query,mapping_status=ont["status"],mesh_id=h["mesh_id"],
                    mesh_label=name,validated=False),"ready_provisional"
    if row["code"] in PILOT and ont["status"] not in ("ontology_ambiguous","ontology_lexical_conflict","lexical_scope_review"):
        return dict(row,query_base=PILOT[row["code"]],mapping_status="seed_candidate",validated=False),"ready_seed"
    return None,"additional_mapping_review"

def build(manifest,lexical,ontology,counts,summary,base_run,ontology_run):
    source=manifest["source_sha256"]
    if lexical["icd_sha256"]!=source or ontology["icd_sha256"]!=source:
        raise ValueError("WHO source versions differ")
    if ontology["mesh_sha256"]!=lexical["mesh_sha256"]:raise ValueError("MeSH source versions differ")
    if summary.get("mode")!="all" or summary.get("snapshot_date")!=manifest["snapshot_date"]:
        raise ValueError("not a matching full baseline")
    original=keyed(manifest["rows"]);lex=keyed(lexical["rows"]);ont=keyed(ontology["rows"]);count=keyed(counts)
    if not (set(original)==set(lex)==set(ont)==set(count)):raise ValueError("category coverage mismatch")
    if manifest["category_count"]!=len(original) or summary["selected_codes"]!=len(original):
        raise ValueError("inventory size mismatch")
    if any(r.get("snapshot_date")!=manifest["snapshot_date"] for r in count.values()):
        raise ValueError("count date mismatch")
    planned=[];review=[];state=collections.Counter()
    for code,row in original.items():
        c=count[code]
        if c["label"]!=row["label"] or c["chapter"]!=row["chapter"]:
            raise ValueError(f"category scope mismatch {code}")
        next_row,status=candidate(row,lex[code],ont[code]);state[status]+=1
        if next_row is not None:
            planned.append(next_row)
        review.append({"code":code,"label":row["label"],"chapter":row["chapter"],
                       "parent":row.get("parent"),"mapping_status":ont[code]["status"],
                       "query_plan_status":status,"baseline_clean":maturity(c) is not None,
                       "baseline_query_type":c["mapping_status"],"baseline_total":integer(c,"total")})
    # Restrict volume matching to ready query plans and internally consistent baseline records.
    # Title-query volume is only a preliminary comparator until re-counted with mapped terms.
    eligible=[r for r in planned if maturity(count[r["code"]]) is not None]
    feat={r["code"]:maturity(count[r["code"]]) for r in eligible}
    peer_rows=[]
    for row in eligible:
        code=row["code"]
        pool=[]
        for other in eligible:
            oc=other["code"]
            if oc==code:continue
            ds=[abs(a-b) for a,b in zip(feat[code],feat[oc])]
            if any(x>math.log(2) for x in ds):continue
            distance=math.sqrt(sum(x*x for x in ds)/3)
            pool.append((distance,oc,other["chapter"],other.get("parent")))
        pool.sort()
        for scope in ("global","chapter","block"):
            subset=[x for x in pool if scope=="global" or (scope=="chapter" and x[2]==row["chapter"])
                    or (scope=="block" and row.get("parent") and x[3]==row["parent"])]
            peers=subset[:10]
            peer_rows.append({"code":code,"scope":scope,"peer_count":len(peers),
                "peer_codes":";".join(x[1] for x in peers),
                "status":"provisional_volume_pool" if len(peers)>=3 else "insufficient_peers"})
    provenance={"version":"icd-followup-v1","source_sha256":source,
        "mesh_sha256":lexical["mesh_sha256"],"snapshot_date":manifest["snapshot_date"],
        "baseline_run":base_run,"ontology_run":ontology_run,
        "baseline_missing_or_error_queries":summary["missing_or_error_queries"],
        "baseline_warning_queries":summary["warning_queries"]}
    next_manifest=provenance|{"category_count":len(planned),"rows":planned,
        "note":"Unvalidated mapping candidates, recount baseline before comparing technologies."}
    report=provenance|{"inventory_codes":len(original),"precision_query_plan_codes":len(planned),
        "plan_status_counts":dict(state),"provisional_volume_eligible_codes":len(eligible),
        "peer_pool_rows":len(peer_rows),
        "peer_pools_with_3_or_more":sum(r["status"]=="provisional_volume_pool" for r in peer_rows),
        "next_phase_queries_per_code":13,"next_phase_planned_queries":13*len(planned),
        "validated_icd_mappings":0,"validated_novelty_claims":0}
    return next_manifest,review,peer_rows,report

def write_csv(path,rows,fields):
    with Path(path).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def main_run(a):
    m=read_json(one(a.baseline,"manifest.json"))
    l=read_json(one(a.ontology,"mesh_candidates.json"))
    o=read_json(one(a.ontology,"ontology_crosswalk.json"))
    c=read_csv(one(a.baseline,"icd_pubmed_counts.csv"))
    s=read_json(one(a.baseline,"summary.json"))
    nxt,review,peers,report=build(m,l,o,c,s,a.baseline_run,a.ontology_run)
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    json_write(out/"precision_manifest.json",nxt)
    json_write(out/"followup_summary.json",report)
    write_csv(out/"mapping_review.csv",review,["code","label","chapter","parent","mapping_status","query_plan_status","baseline_clean","baseline_query_type","baseline_total"])
    write_csv(out/"provisional_volume_peers.csv",peers,["code","scope","peer_count","peer_codes","status"])
    print(json.dumps(report))

def selftest():
    rows=[{"code":f"J4{i}","label":f"Test {i}","chapter":"X","parent":"J40-J47",
           "non_disease_or_special":False} for i in range(4)]
    m={"source_sha256":"x","snapshot_date":"2026-12-09","category_count":4,"rows":rows}
    l={"icd_sha256":"x","mesh_sha256":"y","rows":[{"code":r["code"],"status":"exact_lexical_candidate",
        "mesh_candidates":[{"mesh_label":r["label"],"mesh_id":f"D{i}"}]} for i,r in enumerate(rows)]}
    o={"icd_sha256":"x","mesh_sha256":"y","rows":[{"code":r["code"],"status":"concordant_candidate"} for r in rows]}
    c=[dict(r,total="10000",warning_queries="0",missing_or_error_queries="0",
            **{"2016_2020":"1000","2021_2025":"2000","snapshot_date":"2026-12-09",
               "mapping_status":"unreviewed_title"}) for r in rows]
    s={"mode":"all","snapshot_date":"2026-12-09","selected_codes":4,"missing_or_error_queries":0,"warning_queries":0}
    n,r,p,report=build(m,l,o,c,s,1,2)
    assert len(n["rows"])==4 and report["next_phase_planned_queries"]==52
    assert len(p)==12 and report["peer_pools_with_3_or_more"]==12
    assert all(not x["validated"] for x in n["rows"])
    assert "MeSH Terms:noexp" in n["rows"][0]["query_base"]
    c[0]["warning_queries"]="1"
    assert build(m,l,o,c,s,1,2)[3]["provisional_volume_eligible_codes"]==3
    o["rows"][0]["status"]="ontology_lexical_conflict"
    assert len(build(m,l,o,c,s,1,2)[0]["rows"])==3
    print("ICD baseline followup selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline");p.add_argument("--ontology");p.add_argument("--output")
    p.add_argument("--baseline-run",type=int);p.add_argument("--ontology-run",type=int)
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not all((a.baseline,a.ontology,a.output,a.baseline_run,a.ontology_run)):p.error("artifact paths and run IDs required")
        main_run(a)
