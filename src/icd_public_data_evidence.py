"""ICD public-data feasibility screen. Metadata hits are not validated cohorts.

Bulk GWAS Catalog metadata is joined by explicit ontology identifiers or exact
normalized labels. GEO/Open Targets lookups are bounded pilots, not exhaustive
crawls. No cross-resource count is interpreted as publication novelty.
"""
import argparse
import collections
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import re
import time
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path
from icd_baseline_followup import keyed, read_json, write_csv
from icd_literature_screen import json_write

GWAS_URLS=(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-download-studies-v1.0.3.1.txt",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-download-studies-v1.0.3.1.tsv",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-studies_ontology-annotated_v1.0.2.1.tsv",
)
OT="https://api.2612.platform.opentargets.org/graphql"
NCBI="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PQTL=[
    {"resource":"UKB-PPP","doi":"10.1038/s41586-023-06592-6","url":"https://registry.opendata.aws/ukbppp/",
     "access":"controlled_access_review","data":"population-specific pQTL summary statistics",
     "notes":"Protein-level instrument, ancestry, genome build and reuse approval still required."},
    {"resource":"UKB-PPP Synapse","doi":"10.7303/syn51364943","url":"https://www.synapse.org/#!Synapse:syn51364943/",
     "access":"terms_and_access_review","data":"pGWAS metadata and summary statistics",
     "notes":"Same project as UKB-PPP; not an independent replication cohort."},
]
ID=re.compile(r"(?:MONDO|MESH|MeSH|EFO|DOID|HP|ORPHA)[_:][0-9A-Z]+",re.I)
ACC=re.compile(r"GCST[0-9]+")
def normalize(s):
    return " ".join(re.sub(r"[^a-z0-9]+"," ",unicodedata.normalize("NFKC",s).casefold()).split())

def ids(s):
    return {v.upper().replace(":","_") for v in ID.findall(s or "")}

def get(url,limit=8_000_000,body=None):
    req=urllib.request.Request(url,data=json.dumps(body).encode() if body is not None else None,
        headers={"User-Agent":"ICDResearchEvidence/1.0","Accept":"application/json" if body is not None else "*/*",
                 "Content-Type":"application/json"})
    with urllib.request.urlopen(req,timeout=90) as f:
        raw=f.read(limit+1)
    if len(raw)>limit:raise ValueError("source exceeded size cap")
    return raw

def bulk_gwas():
    errors=[]
    for url in GWAS_URLS:
        try:
            raw=get(url,300_000_000)
            rows=parse_gwas(raw)
            if len({r["accession"] for r in rows})<1000:raise ValueError(f"unexpected bulk record count: {len(rows)} rows")
            return raw,rows,url
        except (OSError,ValueError,UnicodeError) as e:errors.append(url+": "+str(e))
    raise RuntimeError("GWAS bulk download failed: "+"; ".join(errors))

def parse_gwas(raw):
    if raw[:2]==b"\x1f\x8b":raw=gzip.decompress(raw)
    f=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),delimiter="\t")
    need={"STUDY ACCESSION","MAPPED_TRAIT_URI","MAPPED_TRAIT","DISEASE/TRAIT","FULL SUMMARY STATISTICS"}
    if not need.issubset(f.fieldnames or []):raise ValueError("unexpected GWAS metadata columns")
    rows=[]
    for r in f:
        acc=r["STUDY ACCESSION"]
        if not ACC.fullmatch(acc or ""):continue
        rows.append({"accession":acc,"trait":r["DISEASE/TRAIT"],"mapped_trait":r["MAPPED_TRAIT"],
            "ontology_ids":sorted(ids(r["MAPPED_TRAIT_URI"])),
            "summary_stats_reported":(r["FULL SUMMARY STATISTICS"] or "").strip().lower() in ("yes","true","1"),
            "summary_location":r.get("SUMMARY STATS LOCATION") or "",
            "pubmed":r.get("PUBMEDID") or "","initial_sample":r.get("INITIAL SAMPLE SIZE") or "",
            "cohort":r.get("COHORT") or ""})
    return rows

def plans(manifest,lexical,ontology):
    if manifest["source_sha256"]!=ontology["icd_sha256"] or manifest["source_sha256"]!=lexical["icd_sha256"] or ontology["mesh_sha256"]!=lexical["mesh_sha256"]:
        raise ValueError("mapping source mismatch")
    o=keyed(ontology["rows"]);l=keyed(lexical["rows"]);m=keyed(manifest["rows"])
    if set(m)!=set(o) or set(m)!=set(l):raise ValueError("inventory mismatch")
    result=[]
    for c,r in m.items():
        x=o[c];y=l[c]
        if r["non_disease_or_special"]:continue
        conflict=x["status"] in ("ontology_ambiguous","ontology_lexical_conflict","lexical_scope_review")
        labels={r["label"]}
        if not conflict and y["status"]=="exact_lexical_candidate" and len(y["mesh_candidates"])==1:
            labels.add(y["mesh_candidates"][0]["mesh_label"])
        # Preserve only exact category-level IDs. Never substitute a child disease.
        mondo=x["mondo_ids"] if not conflict and len(x["mondo_ids"])==1 else []
        mesh=x["ontology_mesh_ids"] if not conflict and len(x["ontology_mesh_ids"])==1 else []
        if not conflict and not mesh and y["status"]=="exact_lexical_candidate":
            mesh=[h["mesh_id"] for h in y["mesh_candidates"]]
        result.append({"code":c,"label":r["label"],"chapter":r["chapter"],"mapping_status":x["status"],
            "labels":sorted(labels),"mondo_ids":mondo,"ontology_ids":sorted(ids(" ".join(mondo))|{"MESH_"+v for v in mesh}),
            "scope_conflict":conflict})
    return result

def gwas_match(plan,studies):
    by_id=collections.defaultdict(set);by_label=collections.defaultdict(set)
    for i,s in enumerate(studies):
        for ident in s["ontology_ids"]:by_id[ident].add(i)
        for label in re.split(r"[;|]",s["mapped_trait"] or ""):
            if normalize(label):by_label[normalize(label)].add(i)
        if normalize(s["trait"]):by_label[normalize(s["trait"])].add(i)
    counts=[];hits=[]
    for p in plan:
        exact=set();lexical=set()
        if not p["scope_conflict"]:
            for k in p["ontology_ids"]:exact.update(by_id[k])
            for label in p["labels"]:lexical.update(by_label[normalize(label)])
        found=exact|lexical
        by_acc={}
        for i in sorted(found):
            s=studies[i];a=s["accession"];strength="ontology_candidate" if i in exact else "exact_label_candidate"
            prev=by_acc.get(a)
            if prev is None or (strength=="ontology_candidate" and prev["match"]!="ontology_candidate"):
                by_acc[a]={"code":p["code"],"match":strength,**s}
        rows=list(by_acc.values());hits.extend(rows)
        counts.append({"code":p["code"],"label":p["label"],"mapping_status":p["mapping_status"],
            "gwas_status":"mapping_hold" if p["scope_conflict"] else "candidate_metadata_hits" if rows else "no_match_in_snapshot",
            "gwas_studies":len(rows),"ontology_matched_studies":sum(r["match"]=="ontology_candidate" for r in rows),
            "summary_stats_reported":sum(r["summary_stats_reported"] for r in rows),
            "independent_cohorts_verified":0,"dataset_access_verified":0})
    return counts,hits

def json_get(url):
    time.sleep(1.1)
    return json.loads(get(url))

def geo(p):
    # Query metadata only; retrieve at most ten series for manual review.
    terms=[x for x in p["labels"] if not any(k in x for k in '"[]\r\n')]
    if not terms:return {"status":"mapping_hold"}
    q='gse[ETYP] AND "Homo sapiens"[ORGN] AND ('+" OR ".join('"'+x+'"[All Fields]' for x in terms)+")"
    raw=json_get(NCBI+"esearch.fcgi?"+urllib.parse.urlencode({"db":"gds","term":q,"retmode":"json","retmax":10}))
    r=raw["esearchresult"]
    if raw.get("error") or r.get("errorlist") or r.get("warninglist"):
        return {"status":"query_warning","query":q,"response":r}
    count=int(r["count"]);uids=r["idlist"];hits=[]
    if uids:
        summary=json_get(NCBI+"esummary.fcgi?"+urllib.parse.urlencode({"db":"gds","id":",".join(uids),"retmode":"json"}))
        if summary.get("error"):raise ValueError("GEO summary error")
        for uid in uids:
            s=summary["result"][uid];acc=s.get("accession","")
            if re.fullmatch(r"GSE[0-9]+",acc):
                hits.append({"accession":acc,"title":s.get("title"),"summary":s.get("summary"),
                    "sample_count":s.get("n_samples"),"pubmed_ids":s.get("pds",[]),
                    "url":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+acc})
    return {"status":"metadata_candidates" if count else "no_match_in_query","query":q,"count":count,"sampled_series":hits,
            "dataset_access_verified":False}

def ot(p):
    if len(p["mondo_ids"])!=1:return {"status":"mapping_hold"}
    ident=p["mondo_ids"][0].replace(":","_")
    if not re.fullmatch(r"MONDO_[0-9]+",ident):raise ValueError("invalid MONDO ID")
    query='query ($id: String!) { disease(efoId: $id) { id name associatedTargets(page: {index: 0, size: 10}, indirectWeight: 0) {count rows {target {id approvedSymbol} score}}}}'
    data=json.loads(get(OT,body={"query":query,"variables":{"id":ident}}))
    if data.get("errors"):raise ValueError(json.dumps(data["errors"])[:2000])
    disease=data["data"]["disease"]
    if disease is None:return {"status":"ontology_id_not_found","id":ident}
    if disease["id"]!=ident: return {"status":"ontology_redirect_review","requested_id":ident,"disease":disease}
    return {"status":"association_metadata","release":"26.12","disease":disease,
            "causal_targets_verified":0}

def safe_call(fn,p):
    try:return {"code":p["code"],**fn(p)}
    except (OSError,ValueError,KeyError,TypeError) as e:return {"code":p["code"],"status":"request_or_schema_error","error":str(e)}

def run(a):
    m=read_json(a.manifest);l=read_json(a.lexical);o=read_json(a.ontology)
    plan=plans(m,l,o);out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    json_write(out/"public_data_plan.json",{"source_sha256":m["source_sha256"],"rows":plan})
    json_write(out/"pqtl_source_registry.json",PQTL)
    gwas_error=None
    try:
        if a.gwas_file:
            raw=Path(a.gwas_file).read_bytes();studies=parse_gwas(raw);url="provided_bulk_file"
        else:raw,studies,url=bulk_gwas()
    except (OSError,ValueError,RuntimeError) as e:
        gwas_error=str(e);raw=b"";studies=[];url=None
    counts,hits=gwas_match(plan,studies)
    if gwas_error:
        for row in counts:
            row.update(gwas_status="source_unavailable",gwas_studies=None,ontology_matched_studies=None,summary_stats_reported=None)
    write_csv(out/"gwas_disease_feasibility.csv",counts,list(counts[0]))
    json_write(out/"gwas_study_candidates.json",hits)
    # Only an explicitly bounded pilot is allowed; no full-inventory GEO or OT crawling.
    selected=[p for p in plan if not p["scope_conflict"] and p["mondo_ids"]]
    priority={"J45":0,"E11":1,"I21":2,"G20":3}
    selected.sort(key=lambda p:(priority.get(p["code"],99),p["code"]))
    pilot=selected[:a.pilot]
    geos=[safe_call(geo,p) for p in pilot];ots=[safe_call(ot,p) for p in pilot]
    json_write(out/"geo_pilot.json",geos);json_write(out/"opentargets_pilot.json",ots)
    report={"retrieved_at":dt.datetime.now(dt.timezone.utc).isoformat(),"icd_source_sha256":m["source_sha256"],
        "gwas_source":url,"gwas_error":gwas_error,"gwas_sha256":hashlib.sha256(raw).hexdigest() if raw else None,"gwas_source_studies":len({r["accession"] for r in studies}),
        "eligible_inventory_codes":len(plan),"gwas_codes_with_candidates":sum((r["gwas_studies"] or 0)>0 for r in counts),
        "gwas_codes_with_reported_summary_stats":sum((r["summary_stats_reported"] or 0)>0 for r in counts),
        "gwas_code_study_pairs":len(hits),"pilot_codes":[p["code"] for p in pilot],
        "geo_status":dict(collections.Counter(r["status"] for r in geos)),"opentargets_status":dict(collections.Counter(r["status"] for r in ots)),
        "pqtl_registry_entries":len(PQTL),"independent_pqtl_projects":1,"verified_dataset_access":0,"validated_novelty_claims":0}
    json_write(out/"public_data_summary.json",report);print(json.dumps(report))

def selftest():
    header="STUDY ACCESSION\tMAPPED_TRAIT_URI\tMAPPED_TRAIT\tDISEASE/TRAIT\tFULL SUMMARY STATISTICS\tSUMMARY STATS LOCATION\n"
    studies=parse_gwas((header+"GCST123\thttp://purl.obolibrary.org/obo/MONDO_0001\tAsthma\tasthma\tTrue\thttps://example.org/file\n"
        +"GCST124\thttp://purl.obolibrary.org/obo/EFO_0002\tAsthma\tasthma\tFalse\t\n").encode())
    plan=[{"code":"J45","label":"Asthma","mapping_status":"candidate","scope_conflict":False,
        "ontology_ids":["MONDO_0001"],"labels":["Asthma"]},
        {"code":"J46","label":"Asthma","mapping_status":"conflict","scope_conflict":True,
        "ontology_ids":["MONDO_0001"],"labels":["Asthma"]}]
    counts,hits=gwas_match(plan,studies)
    assert counts[0]["gwas_studies"]==2 and counts[0]["summary_stats_reported"]==1
    assert counts[0]["ontology_matched_studies"]==1 and counts[1]["gwas_studies"]==0
    assert {h["match"] for h in hits}=={"ontology_candidate","exact_label_candidate"}
    assert all(h["dataset_access_verified"]==0 for h in counts)
    print("public data evidence selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest");p.add_argument("--lexical");p.add_argument("--ontology");p.add_argument("--output")
    p.add_argument("--gwas-file");p.add_argument("--pilot",type=int,choices=range(0,4),default=3)
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not all((a.manifest,a.lexical,a.ontology,a.output)):p.error("source artifacts and output required")
        run(a)
