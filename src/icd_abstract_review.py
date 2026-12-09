"""Bounded PubMed evidence retrieval and conservative title/abstract screening."""
import argparse
import datetime as dt
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_literature_evidence import packet

URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def request(endpoint,params):
    time.sleep(0.6)
    req=urllib.request.Request(URL+endpoint+"?"+urllib.parse.urlencode(dict(params,tool="ICDResearchEvidence")),
        headers={"User-Agent":"ICDResearchEvidence/1.0"})
    with urllib.request.urlopen(req,timeout=45) as f:
        raw=f.read(8000001)
    if len(raw)>8000000:raise ValueError("response limit")
    return raw

def text(el):
    return " ".join("".join(el.itertext()).split()) if el is not None else ""

def parse_xml(raw):
    root=ET.fromstring(raw)
    if root.tag!="PubmedArticleSet" or root.find(".//ERROR") is not None:raise ValueError("unexpected XML")
    rows=[]
    for article in root.findall("PubmedArticle"):
        med=article.find("MedlineCitation");a=med.find("Article")
        pmid=text(med.find("PMID"))
        if not pmid.isdigit():raise ValueError("invalid PMID")
        sections=[{"label":e.get("Label",""),"text":text(e)} for e in a.findall("Abstract/AbstractText")]
        doi=next((text(e) for e in article.findall("PubmedData/ArticleIdList/ArticleId") if e.get("IdType")=="doi"),"")
        rows.append({"pmid":pmid,"doi":doi,"title":text(a.find("ArticleTitle")),
            "abstract_sections":sections,"abstract_available":bool(sections),
            "publication_types":[text(e) for e in a.findall("PublicationTypeList/PublicationType")],
            "mesh":[text(e) for e in med.findall("MeshHeadingList/MeshHeading/DescriptorName")]})
    return rows

PATTERNS={
    "gwas":r"\b(gwas|genome.wide association)\b",
    "mr":r"\b(mendelian randomi[sz]ation|mr analysis)\b",
    "pqtl":r"\b(pqtls?|protein quantitative trait loc[ui]\w*)\b",
    "coloc":r"\b(colocali[sz]ation|coloc)\b",
    "eqtl":r"\b(eqtls?|expression quantitative trait loc[ui]\w*)\b",
    "east_asian":r"\b(east asian|korean|japanese|chinese|taiwanese)\b",
    "european":r"\b(european ancestry|european descent|european population)\b",
    "single_cell":r"\b(single.cell|scrna.seq)\b",
    "spatial":r"\b(spatial transcriptom\w*|spatial omics)\b",
    "olink":r"\bolink\b",
    "proteomics":r"\b(proteom\w*|olink)\b",
    "metabolomics":r"\bmetabolom\w*\b",
    "biomarker":r"\bbiomarkers?\b",
    "prognosis":r"\b(prognos\w*|survival)\b",
    "tissue":r"\b(tissue.specific|organ.specific|tissues?)\b",
    "drug":r"\b(drug targets?|therapeutic targets?)\b",
    "validation":r"\b(independent cohort|external validation|replication cohort|independent replication)\b",
}
QUESTION_TERMS={
    "gwas_eas":("gwas","east_asian"),"pqtl_mr":("pqtl","mr"),
    "mr_coloc":("mr","coloc"),"eqtl_tissue":("eqtl","tissue"),
    "gwas_single_cell":("gwas","single_cell"),"single_cell_spatial":("single_cell","spatial"),
    "olink_biomarker":("olink","biomarker"),"proteomics_metabolomics":("proteomics","metabolomics"),
    "gwas_eur_eas":("gwas","east_asian","european"),"omics_independent_validation":("validation",),
    "biomarker_prognosis":("biomarker","prognosis"),"drug_target_mr":("drug","mr"),
}
def annotate(record,question):
    # Store only short extracted cues, not assertions about design or novelty.
    sections=record["abstract_sections"]
    full=" ".join([record["title"]]+[s["text"] for s in sections])
    cues={k:bool(re.search(v,full,re.I)) for k,v in PATTERNS.items()}
    required=QUESTION_TERMS[question]
    if question=="omics_independent_validation":
        match=cues["validation"] and any(cues[k] for k in ("proteomics","metabolomics","eqtl","single_cell"))
    else:match=all(cues[k] for k in required)
    limitation_cues=bool(re.search(r"\b(limitations?|further studies|future research|requires validation|small sample)\b",full,re.I))
    return {"pmid":record["pmid"],"doi":record["doi"],"title":record["title"],
        "abstract_available":record["abstract_available"],"method_term_cues":cues,
        "priority":"potential_overlap_review" if match else "broader_context_review",
        "limitations_cue_present":limitation_cues,
        "structured_section_labels":[s["label"] for s in sections if s["label"]],
        "overlap_decision":None,"novelty_validated":False,
        "source":"https://pubmed.ncbi.nlm.nih.gov/"+record["pmid"]+"/"}

def retrieve(task,limit):
    searches={};ids=set()
    for kind,q in task["queries"].items():
        r=json.loads(request("esearch.fcgi",{"db":"pubmed","term":q,"retmode":"json","retmax":limit,"sort":"relevance"}))
        s=r["esearchresult"]
        if r.get("error") or s.get("errorlist") or s.get("warninglist"):
            searches[kind]={"status":"query_warning","query":q,"warnings":s.get("warninglist"),"errors":s.get("errorlist")}
            continue
        found=s["idlist"]
        if not all(isinstance(x,str) and x.isdigit() for x in found):raise ValueError("invalid search ids")
        count=int(s["count"])
        searches[kind]={"status":"ok","query":q,"total":count,"retrieved_ids":found,"truncated":count>len(found)}
        ids.update(found)
    papers=[]
    if ids:
        papers=parse_xml(request("efetch.fcgi",{"db":"pubmed","id":",".join(sorted(ids)),"retmode":"xml"}))
        if {r["pmid"] for r in papers}!=ids:raise ValueError("incomplete efetch")
    # Keep identifiers and derived cues only in public artifacts; abstracts are processed in memory.
    annotations=[annotate(r,task["question"]) for r in papers]
    review=packet(task,annotations)
    review.update(searches=searches,retrieved_at=dt.datetime.now(dt.timezone.utc).isoformat(),
        retrieval_complete=all(s["status"]=="ok" and not s["truncated"] for s in searches.values()),
        sampled_papers=len(papers),potential_overlap_papers=sum(r["priority"]=="potential_overlap_review" for r in annotations))
    return review

def selftest():
    raw=b'<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>1</PMID><Article><ArticleTitle>pQTL and Mendelian randomization</ArticleTitle><Abstract><AbstractText Label="METHODS">Further studies needed.</AbstractText></Abstract></Article></MedlineCitation></PubmedArticle></PubmedArticleSet>'
    r=parse_xml(raw)[0];a=annotate(r,"pqtl_mr")
    assert a["priority"]=="potential_overlap_review" and a["limitations_cue_present"]
    assert a["overlap_decision"] is None and not a["novelty_validated"]
    assert "abstract_sections" not in a
    assert set(QUESTION_TERMS)==set(__import__("icd_question_counts").QUESTIONS)
    print("abstract review selftest passed")

def main():
    p=argparse.ArgumentParser();p.add_argument("--selftest",action="store_true")
    p.add_argument("--plan");p.add_argument("--output");p.add_argument("--pilot",type=int,choices=range(1,4),default=3)
    p.add_argument("--limit",type=int,choices=range(1,21),default=10)
    a=p.parse_args()
    if a.selftest:return selftest()
    if not a.plan or not a.output:p.error("plan and output required")
    tasks=json.loads(Path(a.plan).read_text(encoding="utf-8"))
    chosen=[]
    for t in tasks:
        if t["code"] not in {x["code"] for x in chosen}:chosen.append(t)
        if len(chosen)==a.pilot:break
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    results=[]
    for t in chosen:
        try:r=retrieve(t,a.limit)
        except (OSError,ValueError,KeyError,ET.ParseError) as e:
            r={"code":t["code"],"question":t["question"],"status":"request_or_schema_error","error":str(e),"validated_novelty":False}
            results.append(r);break
        results.append(r)
        (out/"abstract_review.json").write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding="utf-8")
    (out/"abstract_review.json").write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding="utf-8")
    report={"planned":len(chosen),"returned":len(results),"errors":sum(r.get("status")=="request_or_schema_error" for r in results),
        "sampled_papers":sum(r.get("sampled_papers",0) for r in results),"validated_novelty_claims":0}
    (out/"abstract_review_summary.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps(report))
    return int(bool(report["errors"] or len(results)!=len(chosen)))
if __name__=="__main__":raise SystemExit(main())
