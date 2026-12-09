"""Conservative WHO ICD-10 -> MONDO -> MeSH candidate crosswalk (SSSOM).

Only exactMatch relations from the explicit WHO and MeSH mapping sets are chained.
Subcategory evidence is recorded but never promoted to category equivalence.
All outputs require scope review before a PubMed mapping is marked validated.
"""
import argparse
import collections
import csv
import hashlib
import io
import json
import re
from pathlib import Path
from icd_literature_screen import download, json_write

ROOT="https://raw.githubusercontent.com/monarch-initiative/mondo/master/src/ontology/mappings/"
FILES={"who":"mondo_exactmatch_icd10who.sssom.tsv","mesh":"mondo_exactmatch_mesh.sssom.tsv"}
WHO_ID=re.compile(r"^ICD10WHO:([A-Z][0-9]{2}(?:\.[A-Z0-9]+)?)$",re.I)
MESH_ID=re.compile(r"^MESH:(D[0-9]+)$",re.I)

def parse(raw, kind):
    lines=raw.decode("utf-8-sig").splitlines()
    header=[l for l in lines if l.startswith("#")]
    data=csv.DictReader((l for l in lines if l and not l.startswith("#")),delimiter="\t")
    required={"subject_id","object_id","predicate_id"}
    if not required.issubset(data.fieldnames or []):
        raise ValueError(f"Invalid SSSOM header {kind}")
    pattern=WHO_ID if kind=="who" else MESH_ID
    records=[]
    for r in data:
        if r["predicate_id"]!="skos:exactMatch":continue
        s,o=r["subject_id"],r["object_id"]
        if not s.startswith("MONDO:"):
            s,o=o,s
        match=pattern.fullmatch(o)
        if not s.startswith("MONDO:") or not match:continue
        records.append({"mondo":s,"external":match.group(1).upper(),
                        "justification":r.get("mapping_justification",""),
                        "source_object":o})
    return records,header

def build(manifest, lexical, who, mesh):
    if lexical["icd_sha256"]!=manifest["source_sha256"]:
        raise ValueError("Mixed ICD source versions")
    prior={r["code"]:r for r in lexical["rows"]}
    codes={r["code"] for r in manifest["rows"]}
    if set(prior)!=codes or len(prior)!=len(lexical["rows"]):
        raise ValueError("Missing or duplicate lexical rows")
    who_by=collections.defaultdict(set);sub_by=collections.defaultdict(set);mesh_by=collections.defaultdict(set)
    for r in who:
        ident=r["external"]
        if "." in ident:
            sub_by[ident.split(".",1)[0]].add((ident,r["mondo"]))
        elif ident in codes:
            who_by[ident].add(r["mondo"])
    for r in mesh:
        mesh_by[r["mondo"]].add(r["external"])
    result=[]
    for row in manifest["rows"]:
        code=row["code"];old=prior[code]
        direct=sorted(who_by[code])
        chains=sorted((m,d) for m in direct for d in mesh_by[m])
        mesh_ids=sorted({d for _,d in chains})
        lex_ids=sorted({m["mesh_id"] for m in old["mesh_candidates"]})
        if row["non_disease_or_special"]:
            status="special_scope_review"
        elif len(mesh_ids)>1 or len(direct)>1:
            status="ontology_ambiguous"
        elif len(mesh_ids)==1 and lex_ids and mesh_ids!=lex_ids:
            status="ontology_lexical_conflict"
        elif len(mesh_ids)==1 and mesh_ids==lex_ids:
            status="concordant_candidate"
        elif len(mesh_ids)==1:
            status="ontology_candidate"
        elif direct:
            status="mondo_only"
        elif old["status"]=="exact_lexical_candidate":
            status="lexical_only_candidate"
        elif old["status"] in ("ambiguous","scope_review_required"):
            status="lexical_scope_review"
        elif sub_by[code]:
            status="subcategory_evidence_only"
        else:
            status="unmatched"
        result.append({"code":code,"label":row["label"],"chapter":row["chapter"],
            "parent":row.get("parent"),"lexical_status":old["status"],"lexical_mesh_ids":lex_ids,
            "mondo_ids":direct,"ontology_mesh_ids":mesh_ids,
            "exact_chains":[{"mondo":m,"mesh_id":d} for m,d in chains],
            "subcategory_evidence":[{"code":c,"mondo":m} for c,m in sorted(sub_by[code])],
            "status":status,"validated":False})
    return result

def main_run(a):
    manifest=json.loads(Path(a.manifest).read_text(encoding="utf-8"))
    lexical=json.loads(Path(a.lexical).read_text(encoding="utf-8"))
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    sources={};parsed={}
    for kind,filename in FILES.items():
        url=ROOT+filename
        raw=download(url,64_000_000)
        records,header=parse(raw,kind)
        if not records:raise ValueError(f"No exact {kind} records")
        parsed[kind]=records
        sources[kind]={"url":url,"sha256":hashlib.sha256(raw).hexdigest(),
            "exact_records":len(records),"sssom_metadata":header}
        (out/filename).write_bytes(raw)
    rows=build(manifest,lexical,parsed["who"],parsed["mesh"])
    summary={"category_count":len(rows),"status_counts":dict(collections.Counter(r["status"] for r in rows)),
             "who_exact_records":len(parsed["who"]),"mesh_exact_records":len(parsed["mesh"]),
             "direct_ontology_category_codes":sum(bool(r["mondo_ids"]) for r in rows),
             "direct_ontology_mesh_codes":sum(bool(r["ontology_mesh_ids"]) for r in rows),
             "new_mesh_candidate_codes":sum(r["status"]=="ontology_candidate" and r["lexical_status"]=="unmatched" for r in rows),
             "validated_codes":0}
    json_write(out/"ontology_crosswalk.json",{"icd_sha256":manifest["source_sha256"],
        "mesh_sha256":lexical["mesh_sha256"],"sources":sources,"rows":rows})
    json_write(out/"ontology_summary.json",summary)
    print(json.dumps(summary))

def selftest():
    header="subject_id\tpredicate_id\tobject_id\tmapping_justification\n"
    who,_=parse((header+"MONDO:1\tskos:exactMatch\tICD10WHO:J45\tx\n"
        "MONDO:2\tskos:exactMatch\tICD10WHO:J44.1\tx\n"
        "MONDO:3\tskos:exactMatch\tICD10CM:J44\tx\n"
        "MONDO:4\tskos:broadMatch\tICD10WHO:J44\tx\n").encode(),"who")
    mesh,_=parse((header+"MONDO:1\tskos:exactMatch\tMESH:D001249\tx\n").encode(),"mesh")
    assert len(who)==2 and len(mesh)==1
    rows=[{"code":c,"label":c,"chapter":"X","non_disease_or_special":False} for c in ("J45","J44")]
    lex={"icd_sha256":"x","rows":[{"code":"J45","status":"exact_lexical_candidate",
        "mesh_candidates":[{"mesh_id":"D001249"}]},{"code":"J44","status":"unmatched","mesh_candidates":[]}]}
    result=build({"source_sha256":"x","rows":rows},lex,who,mesh)
    assert result[0]["status"]=="concordant_candidate"
    assert result[1]["status"]=="subcategory_evidence_only"
    assert not any(r["validated"] for r in result)
    print("MONDO crosswalk selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest");p.add_argument("--lexical");p.add_argument("--output")
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not all((a.manifest,a.lexical,a.output)):p.error("manifest, lexical, output required")
        main_run(a)
