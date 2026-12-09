"""Question-level co-mention counts for maturity-matched discovery.

Counts are exploratory intersections, not verified studies of a causal question.
All dates, queries, translations, errors and zero counts retain provenance.
"""
import argparse
import csv
import datetime as dt
import json
from pathlib import Path
from icd_literature_screen import PILOT, TECH, esearch, json_write

EAS='("East Asian"[tiab] OR "East Asians"[tiab] OR "East Asia"[tiab] OR Korean[tiab] OR Japanese[tiab] OR Chinese[tiab] OR Taiwanese[tiab] OR "East Asian ancestry"[tiab])'
EUR='("European ancestry"[tiab] OR "European descent"[tiab] OR "European population"[tiab] OR "European populations"[tiab])'
PQTL='(pQTL[tiab] OR pQTLs[tiab] OR "protein quantitative trait locus"[tiab] OR "protein quantitative trait loci"[tiab])'
EQTL='(eQTL[tiab] OR eQTLs[tiab] OR "expression quantitative trait locus"[tiab] OR "expression quantitative trait loci"[tiab])'
COLOC='(colocalization[tiab] OR colocalisation[tiab] OR coloc[tiab])'
VALIDATION='("independent cohort"[tiab] OR "independent cohorts"[tiab] OR "external validation"[tiab] OR "replication cohort"[tiab] OR "independent replication"[tiab])'
TISSUE='(tissue[tiab] OR tissues[tiab] OR "tissue-specific"[tiab] OR "organ-specific"[tiab])'
BIOMARKER='(biomarker[tiab] OR biomarkers[tiab])'
PROGNOSIS='("Prognosis"[MeSH Terms] OR prognosis[tiab] OR prognostic[tiab] OR survival[tiab])'
DRUG='("drug target"[tiab] OR "drug targets"[tiab] OR "drug-target"[tiab] OR "therapeutic target"[tiab] OR "therapeutic targets"[tiab])'

QUESTIONS={
 "gwas_eas":(TECH["gwas"],EAS),
 "pqtl_mr":(PQTL,TECH["mr"]),
 "mr_coloc":(TECH["mr"],COLOC),
 "eqtl_tissue":(EQTL,TISSUE),
 "gwas_single_cell":(TECH["gwas"],TECH["single_cell"]),
 "single_cell_spatial":(TECH["single_cell"],TECH["spatial"]),
 "olink_biomarker":("Olink[tiab]",BIOMARKER),
 "proteomics_metabolomics":(TECH["proteomics"],TECH["metabolomics"]),
 "gwas_eur_eas":(TECH["gwas"],EUR,EAS),
 "omics_independent_validation":(f'({TECH["proteomics"]} OR {TECH["transcriptomics"]} OR {TECH["metabolomics"]})',VALIDATION),
 "biomarker_prognosis":(BIOMARKER,PROGNOSIS),
 "drug_target_mr":(DRUG,TECH["mr"]),
}

def queries(row):
    base=f'({row["query_base"]}) AND ("2021/01/01"[Date - Publication] : "2025/12/31"[Date - Publication])'
    result={"recent_total":base}
    for k,terms in QUESTIONS.items():
        # Component counts support subsequent conditional gap analysis.
        for i,term in enumerate(terms,1):
            result[f"{k}_component_{i}"]=base+" AND ("+term+")"
        result[k]=base+" AND "+" AND ".join("("+t+")" for t in terms)
    return result

def batch(a):
    manifest=json.loads(Path(a.manifest).read_text(encoding="utf-8"))
    if not 0<=a.shard<a.shards:raise ValueError("invalid shard")
    rows=[r for r in manifest["rows"] if r["code"] in PILOT][a.shard::a.shards]
    out=Path(a.output)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("w",encoding="utf-8") as f:
        for row in rows:
            cache={}
            for metric,query in queries(row).items():
                if query not in cache:cache[query]=esearch(query)
                record={"code":row["code"],"metric":metric,"query":query,
                    "icd_sha256":manifest["source_sha256"],"snapshot_date":manifest["snapshot_date"],
                    "retrieved_at":dt.datetime.now(dt.timezone.utc).isoformat(),**cache[query]}
                f.write(json.dumps(record,ensure_ascii=False)+"\n")
                f.flush()
    print(json.dumps({"shard":a.shard,"codes":len(rows)}))

def aggregate(a):
    manifest=json.loads(Path(a.manifest).read_text(encoding="utf-8"))
    rows=[r for r in manifest["rows"] if r["code"] in PILOT]
    data={}
    for file in sorted(Path(a.input_dir).rglob("question-*.jsonl")):
        for line in file.read_text(encoding="utf-8").splitlines():
            r=json.loads(line)
            if r["icd_sha256"]!=manifest["source_sha256"] or r["snapshot_date"]!=manifest["snapshot_date"]:
                raise ValueError("mixed provenance")
            key=(r["code"],r["metric"],r["query"])
            if key in data:raise ValueError("duplicate result")
            data[key]=r
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    results=[]
    expected=ok=warn=missing=inconsistent=0
    for row in rows:
        qs=queries(row)
        vals={}
        for metric,q in qs.items():
            r=data.get((row["code"],metric,q),{})
            expected+=1
            status=r.get("status")
            if status=="ok":
                vals[metric]=r["count"];ok+=1
            elif status=="query_warning":
                vals[metric]=None;warn+=1
            else:
                vals[metric]=None;missing+=1
        for question,terms in QUESTIONS.items():
            n=vals[question]
            denom=vals["recent_total"]
            components=[vals[f"{question}_component_{i}"] for i in range(1,len(terms)+1)]
            complete=all(v is not None for v in [n,denom]+components)
            consistent=complete and 0<=n<=min([denom]+components) and all(v<=denom for v in components)
            inconsistent+=complete and not consistent
            results.append({"code":row["code"],"label":row["label"],"question":question,
                "recent_total":denom,"intersection":n,"component_1":components[0],
                "component_2":components[1],"component_3":components[2] if len(components)>2 else None,
                "per_1000_recent":round(1000*n/denom,5) if consistent and denom else None,
                "per_1000_component_1":round(1000*n/components[0],5) if consistent and components[0] else None,
                "status":"candidate_query_only" if consistent else "hold",
                "mapping_status":row["mapping_status"],"snapshot_date":manifest["snapshot_date"]})
    with (out/"question_counts.csv").open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(results[0]) if results else ["code"])
        writer.writeheader();writer.writerows(results)
    summary={"codes":len(rows),"question_types":len(QUESTIONS),"question_rows":len(results),
        "expected_query_records":expected,"clean_query_records":ok,"warning_records":warn,
        "missing_records":missing,"inconsistent_intersections":inconsistent,
        "validated_research_gaps":0,"note":"Co-mention screening, not evidence of actual design or novelty."}
    json_write(out/"question_summary.json",summary);print(json.dumps(summary))
    return int(bool(missing or inconsistent or not rows))

def selftest():
    q=queries({"query_base":PILOT["I63"]})
    assert len(QUESTIONS)==12 and len(q)==38
    assert "2025/12/31" in q["pqtl_mr"] and PQTL in q["pqtl_mr"] and TECH["mr"] in q["pqtl_mr"]
    assert EAS in q["gwas_eur_eas"] and EUR in q["gwas_eur_eas"]
    assert len({k for k in q})==len(q)
    print("Question query generation selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    sub.add_parser("selftest")
    b=sub.add_parser("batch");b.add_argument("--manifest",required=True);b.add_argument("--shard",type=int,required=True);b.add_argument("--shards",type=int,required=True);b.add_argument("--output",required=True)
    a=sub.add_parser("aggregate");a.add_argument("--manifest",required=True);a.add_argument("--input-dir",required=True);a.add_argument("--output",required=True)
    args=p.parse_args()
    if args.command=="selftest":selftest()
    elif args.command=="batch":batch(args)
    else:raise SystemExit(aggregate(args))
