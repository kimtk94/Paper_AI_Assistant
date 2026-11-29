"""Bounded PubMed metadata pilot from immutable PMID membership artifact."""
import argparse
import collections
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

ARCHIVE_SHA="1065b382eb2cead2e862622afdb5f36fa71b10a784527bede806630bd45a9b57"
MEMBERSHIP_SHA="8aef0df338c1540d1e69b2037644f974fe6f489cc79fd2fd87a4207b9041e709"
BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SKKU=re.compile(r"\b(?:sung\s*kyun\s*kwan)\s+university\b",re.I)
DOI=re.compile(r"10\.\d{4,9}/\S+",re.I)

def sha(raw): return hashlib.sha256(raw).hexdigest()
def text(node): return " ".join("".join(node.itertext()).split()) if node is not None else None
def val(node,path): return text(node.find(path))
def sortkey(p): return (sha(p.encode()),int(p))

def load_memberships(path):
    raw=Path(path).read_bytes()
    if sha(raw)!=ARCHIVE_SHA: raise ValueError("archive digest mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.getinfo("pmid_memberships.tsv").file_size>2_000_000: raise ValueError("membership size cap")
        tsv=z.read("pmid_memberships.tsv")
        report=json.loads(z.read("report.json"))
    if sha(tsv)!=MEMBERSHIP_SHA or report.get("memberships_sha256")!=MEMBERSHIP_SHA or report.get("status")!="OVERLAP_RECONCILED":
        raise ValueError("membership provenance mismatch")
    rows={}
    for r in csv.DictReader(io.StringIO(tsv.decode()),delimiter="\t"):
        p=r["pmid"]; years=r["search_years"].split(",")
        if not re.fullmatch(r"[1-9][0-9]*",p) or p in rows or not 1<=len(years)<=2 or years!=sorted(set(years)) or any(y not in [str(i) for i in range(2020,2027)] for y in years):
            raise ValueError("bad membership row")
        rows[p]=years
    if len(rows)!=26174 or sum(len(y)==2 for y in rows.values())!=2878: raise ValueError("unexpected population")
    return rows

def select(rows):
    groups={"single":[],"adjacent":[],"nonadjacent":[]}
    for p,y in rows.items():
        key="single" if len(y)==1 else ("adjacent" if int(y[1])-int(y[0])==1 else "nonadjacent")
        groups[key].append(p)
    result={}
    for k,n in (("single",20),("adjacent",10),("nonadjacent",10)):
        if len(groups[k])<n: raise ValueError("insufficient stratum")
        for p in sorted(groups[k],key=sortkey)[:n]: result[p]=k
    return result

def fetch(ids):
    data=urllib.parse.urlencode(dict(db="pubmed",id=",".join(ids),retmode="xml",tool="skku_paper_audit")).encode()
    req=urllib.request.Request(BASE,data=data,headers={"User-Agent":"SKKU-Paper-Audit/1.0"})
    for attempt in range(3):
        time.sleep(.4)
        try:
            with urllib.request.urlopen(req,timeout=60) as r:
                raw=r.read(10_000_001)
            if len(raw)>10_000_000: raise ValueError("response cap")
            return raw
        except OSError:
            if attempt==2: raise
            time.sleep(2**(attempt+1))

def normalize_doi(s):
    s=re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)","",s.strip(),flags=re.I).lower()
    return s if DOI.fullmatch(s) else None

def date_record(node,kind):
    return {"kind":kind,"attributes":dict(node.attrib),"year":val(node,"Year"),"month":val(node,"Month"),"day":val(node,"Day"),"medline_date":val(node,"MedlineDate"),"season":val(node,"Season")}

def parse_article(node,years,stratum):
    med=node.find("MedlineCitation"); art=med.find("Article")
    pmid=val(med,"PMID")
    identifiers=[{"type":x.get("IdType"),"value":text(x)} for x in node.findall("PubmedData/ArticleIdList/ArticleId")]
    doi_raw=[x["value"] for x in identifiers if x["type"]=="doi" and x["value"]]
    doi_raw += [text(x) for x in art.findall("ELocationID") if x.get("EIdType")=="doi" and x.get("ValidYN")!="N" and text(x)]
    valid=sorted({v for v in map(normalize_doi,doi_raw) if v})
    doi_status="MISSING" if not doi_raw else "VALID_SINGLE" if len(valid)==1 and all(normalize_doi(x) for x in doi_raw) else "HOLD_CONFLICT_OR_INVALID"
    dates=[]
    for path,kind in (("Journal/JournalIssue/PubDate","journal_issue"),("ArticleDate","article_date")):
        dates.extend(date_record(x,kind) for x in art.findall(path))
    dates.extend(date_record(x,"history") for x in node.findall("PubmedData/History/PubMedPubDate"))
    # Deterministic analytical year, not a replacement for source dates.
    journal=[x["year"] for x in dates if x["kind"]=="journal_issue" and re.fullmatch(r"\d{4}",x["year"] or "")]
    electronic=[x["year"] for x in dates if x["kind"]=="article_date" and x["attributes"].get("DateType","").lower()=="electronic" and re.fullmatch(r"\d{4}",x["year"] or "")]
    canonical=journal[0] if len(set(journal))==1 else min(electronic) if not journal and electronic else None
    basis="journal_issue_explicit_year" if canonical and journal else "electronic_article_year" if canonical else "NOT_VERIFIED"
    publication_years={x["year"] for x in dates if x["kind"] in ("journal_issue","article_date") or (x["kind"]=="history" and x["attributes"].get("PubStatus") in ("epublish","ppublish","aheadofprint"))}
    authors=[]
    for i,a in enumerate(art.findall("AuthorList/Author"),1):
        aff=[text(x) for x in a.findall("AffiliationInfo/Affiliation") if text(x)]
        authors.append({"position":i,"last_name":val(a,"LastName"),"fore_name":val(a,"ForeName"),"initials":val(a,"Initials"),"collective_name":val(a,"CollectiveName"),"identifiers":[{"source":x.get("Source"),"value":text(x)} for x in a.findall("Identifier")],"affiliations":aff,"skku_explicit_phrase":any(SKKU.search(x) for x in aff)})
    return {"pmid":pmid,"search_years":years,"sample_stratum":stratum,"title":val(art,"ArticleTitle"),"journal":val(art,"Journal/Title"),"abstract_sections":[{"label":x.get("Label"),"text":text(x)} for x in art.findall("Abstract/AbstractText")],"identifiers":identifiers,"doi_raw":doi_raw,"doi":valid[0] if doi_status=="VALID_SINGLE" else None,"doi_status":doi_status,"publication_dates":dates,"canonical_year":canonical,"canonical_year_basis":basis,"canonical_year_in_search":canonical in years if canonical else None,"search_years_explicitly_supported":all(y in publication_years for y in years),"authors":authors,"author_list_complete":art.find("AuthorList") is not None and art.find("AuthorList").get("CompleteYN")=="Y","affiliation_status":"EXPLICIT_SKKU_PHRASE" if any(a["skku_explicit_phrase"] for a in authors) else "NOT_VERIFIED","publication_types":[text(x) for x in art.findall("PublicationTypeList/PublicationType")],"record_status":"METADATA_ONLY","independently_verified":False,"production_promoted":False}

def parse_batch(raw,requested,rows,selection):
    root=ET.fromstring(raw)
    if root.tag!="PubmedArticleSet": raise ValueError("unexpected XML root")
    found={}
    for node in root:
        if node.tag=="PubmedArticle": p=val(node,"MedlineCitation/PMID")
        elif node.tag=="PubmedBookArticle": p=val(node,"BookDocument/PMID")
        else: raise ValueError("unsupported response node "+node.tag)
        if p not in requested or p in found: raise ValueError("unexpected or duplicate PMID")
        found[p]=parse_article(node,rows[p],selection[p]) if node.tag=="PubmedArticle" else {"pmid":p,"search_years":rows[p],"sample_stratum":selection[p],"record_status":"BOOK_METADATA_HOLD","production_promoted":False}
    if set(found)!=set(requested): raise ValueError("missing requested PMID")
    return [found[p] for p in requested]

def run(archive,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"independently_verified":0,"raw_batches":[]}
    try:
        rows=load_memberships(archive); selection=select(rows); ids=list(selection); records=[]
        for i in range(0,len(ids),10):
            batch=ids[i:i+10]; raw=fetch(batch); name=f"batch_{i//10+1:02}.xml"
            (out/name).write_bytes(raw)
            report["raw_batches"].append({"name":name,"sha256":sha(raw),"requested_pmids":batch})
            records.extend(parse_batch(raw,batch,rows,selection))
        articles=[r for r in records if r["record_status"]=="METADATA_ONLY"]
        output=out/"publications.jsonl"
        output.write_text("".join(json.dumps(r,ensure_ascii=False,sort_keys=True)+"\n" for r in records),encoding="utf8")
        report.update(status="PILOT_METADATA_STAGED",requested=len(ids),returned=len(records),article_metadata=len(articles),book_hold=len(records)-len(articles),strata=dict(collections.Counter(selection.values())),doi_status=dict(collections.Counter(r["doi_status"] for r in articles)),affiliation_status=dict(collections.Counter(r["affiliation_status"] for r in articles)),author_rows=sum(len(r["authors"]) for r in articles),abstract_present=sum(bool(r["abstract_sections"]) for r in articles),canonical_year_present=sum(r["canonical_year"] is not None for r in articles),canonical_year_in_search=sum(r["canonical_year_in_search"] is True for r in articles),date_support_by_stratum={s:dict(collections.Counter(str(r["search_years_explicitly_supported"]) for r in articles if r["sample_stratum"]==s)) for s in set(selection.values())},output_sha256=sha(output.read_bytes()))
    except Exception as exc:
        report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="PILOT_METADATA_STAGED"

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",required=True);p.add_argument("--out",required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.archive,a.out) else 1)
