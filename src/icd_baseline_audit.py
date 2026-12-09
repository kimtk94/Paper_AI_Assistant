"""Audit archived baseline search results without issuing any API requests.

A transport-successful PubMed response with an unrecognized phrase is not a
valid zero. Preserve no-hit notices separately; neither class proves absence
of relevant studies. Never rewrite raw records or automatically broaden scope.
"""
import argparse
import collections
import json
from pathlib import Path
from icd_literature_screen import build_queries, json_write
from icd_baseline_followup import keyed, read_json, write_csv

def classify(record):
    if record is None or record.get("status")=="request_error":
        return "missing_or_error"
    status=record["status"]
    if status not in ("ok","query_warning"):
        raise ValueError(f"unexpected status {status}")
    n=record.get("count")
    if not isinstance(n,int) or isinstance(n,bool) or n<0:
        raise ValueError("invalid count")
    errors={k:v for k,v in record.get("query_errors",{}).items() if v}
    warnings={k:v for k,v in record.get("warnings",{}).items() if v}
    if errors:return "query_error"
    if warnings.get("quotedphrasesnotfound"):return "phrase_not_found"
    if warnings.get("phrasesignored"):return "phrase_ignored"
    if set(warnings)=={"outputmessages"} and n==0 and all(
            x.strip().lower()=="no items found." for x in warnings["outputmessages"]):
        return "no_hits_notice"
    if status=="ok" and not warnings:return "clean"
    return "other_warning"

def audit(manifest,files):
    rows=keyed(manifest["rows"])
    snapshot=manifest["snapshot_date"];source=manifest["source_sha256"]
    expected={(code,metric,q) for code,row in rows.items()
              for metric,q in build_queries(row,snapshot,"all").items()}
    records={};origins={}
    for path in sorted(files):
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            r=json.loads(line);key=(r["code"],r["metric"],r["query"])
            if r["source_sha256"]!=source or r["snapshot_date"]!=snapshot or key not in expected:
                raise ValueError(f"mismatched source/query: {key[:2]}")
            if key in origins and origins[key]!=str(path):
                raise ValueError(f"duplicate cross-shard record {key[:2]}")
            records[key]=r;origins[key]=str(path)
    classes=collections.Counter();by_code=collections.defaultdict(collections.Counter)
    review=[]
    for code,metric,q in sorted(expected):
        r=records.get((code,metric,q));kind=classify(r)
        classes[kind]+=1;by_code[code][kind]+=1
        if kind!="clean":
            review.append({"code":code,"label":rows[code]["label"],"chapter":rows[code]["chapter"],
                "special_scope":rows[code]["non_disease_or_special"],"metric":metric,
                "classification":kind,"count":r.get("count") if r else None,
                "query":q,"query_translation":r.get("query_translation","") if r else "",
                "warnings":json.dumps(r.get("warnings",{}),ensure_ascii=False) if r else "",
                "query_errors":json.dumps(r.get("query_errors",{}),ensure_ascii=False) if r else ""})
    queue=[]
    for code,row in rows.items():
        c=by_code[code];bad=sum(n for k,n in c.items() if k not in ("clean","no_hits_notice","missing_or_error"))
        if row["non_disease_or_special"]:decision="special_scope_review"
        elif bad:decision="mapping_repair_required"
        elif c["missing_or_error"]:decision="recover_missing"
        elif c["no_hits_notice"]:decision="verify_zero_with_synonyms"
        else:decision="clean_provisional"
        queue.append({"code":code,"label":row["label"],"chapter":row["chapter"],"decision":decision,
            "clean":c["clean"],"no_hits_notice":c["no_hits_notice"],"phrase_not_found":c["phrase_not_found"],
            "other_invalid_or_warning":bad-c["phrase_not_found"],"missing_or_error":c["missing_or_error"]})
    summary={"snapshot_date":snapshot,"source_sha256":source,"inventory_codes":len(rows),
        "expected_queries":len(expected),"records_returned":len(records),
        "classification_counts":dict(classes),
        "codes_with_phrase_not_found":sum(c["phrase_not_found"]>0 for c in by_code.values()),
        "codes_with_no_hits_notice":sum(c["no_hits_notice"]>0 for c in by_code.values()),
        "queue_counts":dict(collections.Counter(r["decision"] for r in queue)),
        "validated_novelty_claims":0}
    return summary,review,queue

def main_run(a):
    m=read_json(a.manifest);files=list(Path(a.parts).rglob("part-*.jsonl"))
    if not files:raise ValueError("no checkpoint files")
    s,r,q=audit(m,files)
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    json_write(out/"baseline_audit_summary.json",s)
    write_csv(out/"baseline_query_review.csv",r,["code","label","chapter","special_scope","metric","classification","count","query","query_translation","warnings","query_errors"])
    write_csv(out/"baseline_repair_queue.csv",q,["code","label","chapter","decision","clean","no_hits_notice","phrase_not_found","other_invalid_or_warning","missing_or_error"])
    print(json.dumps(s))

def selftest():
    assert classify(None)=="missing_or_error"
    assert classify({"status":"ok","count":0})=="clean"
    w={"status":"query_warning","count":0,"warnings":{"phrasesignored":[],"quotedphrasesnotfound":[],"outputmessages":["No items found."]}}
    assert classify(w)=="no_hits_notice"
    w["warnings"]["quotedphrasesnotfound"]=["bad term"]
    assert classify(w)=="phrase_not_found"
    w["query_errors"]={"fieldsnotfound":["bad"]}
    assert classify(w)=="query_error"
    assert classify({"status":"query_warning","count":3,"warnings":{"phrasesignored":["word"]}})=="phrase_ignored"
    print("baseline audit selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest");p.add_argument("--parts");p.add_argument("--output")
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not all((a.manifest,a.parts,a.output)):p.error("manifest, parts and output required")
        main_run(a)
