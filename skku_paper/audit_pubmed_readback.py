"""Read-only independent DOM audit and exact identifier comparison of pinned staging artifacts."""
import argparse
from collections import Counter,defaultdict
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import tempfile
from xml.dom import minidom,Node
import zipfile

PILOT_SHA="5fffdcafc2b556c3da8815efa5253ce05a9d8132cadde90275fb897e8011ee04"
CATALOG_SHA="1b59d5fe70580c75ccb3b8fc5026a308f84e2da1265df02c3d77a9e73c01fa0d"
JSONL_SHA="5553384b0a3785e01d9713e6ea15d08c8c343732baace603e523cc993704b41f"

def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok,msg):
    if not ok: raise ValueError(msg)
def read_zip(path,digest):
    require(sha(Path(path).read_bytes())==digest,"archive SHA mismatch")
    z=zipfile.ZipFile(path)
    require(len(z.namelist())==len(set(z.namelist())) and sum(x.file_size for x in z.infolist())<40_000_000,"ZIP manifest/cap")
    require(z.testzip() is None,"ZIP CRC failure")
    return z
def children(node,tag):
    return [n for n in node.childNodes if n.nodeType==Node.ELEMENT_NODE and n.tagName==tag]
def nodes(node,path):
    for part in path.split("/"):
        node=[c for n in node for c in children(n,part)]
    return node
def one(node,path):
    r=nodes([node],path)
    return r[0] if r else None
def value(n):
    if n is None: return None
    def flatten(x):
        return x.data if x.nodeType in (Node.TEXT_NODE,Node.CDATA_SECTION_NODE) else "".join(flatten(c) for c in x.childNodes)
    return " ".join(flatten(n).split())
def get(n,p): return value(one(n,p))
def attr(n,k): return n.getAttribute(k) if n.hasAttribute(k) else None
def norm_doi(x):
    if not x: return None
    x=re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)","",x.strip(),flags=re.I).lower()
    return x if re.fullmatch(r"10\.[0-9]{4,9}/\S+",x) else None
def norm_pmid(x):
    if x is None: return None
    x=str(x).strip().rstrip("/")
    m=re.fullmatch(r"(?:(?:https?://(?:pubmed\.ncbi\.nlm\.nih\.gov/|www\.ncbi\.nlm\.nih\.gov/pubmed/))|(?:PMID:\s*))?([1-9][0-9]*)",x,re.I)
    return m.group(1) if m else None
def title_key(x):
    return "".join(c for c in (x or "").casefold() if c.isalnum())
def verify_record(node,r):
    med=one(node,"MedlineCitation"); art=one(med,"Article")
    require(get(med,"PMID")==r["pmid"],"PMID mismatch")
    require(r["record_status"]=="METADATA_ONLY" and r["independently_verified"] is False and r["production_promoted"] is False,"unsafe state")
    require(get(art,"ArticleTitle")==r["title"] and get(art,"Journal/Title")==r["journal"],"title/journal mismatch")
    require([{"label":attr(x,"Label"),"text":value(x)} for x in nodes([art],"Abstract/AbstractText")]==r["abstract_sections"],"abstract mismatch")
    ids=[{"type":attr(x,"IdType"),"value":value(x)} for x in nodes([node],"PubmedData/ArticleIdList/ArticleId")]
    require(ids==r["identifiers"],"identifier mismatch")
    raw=[x["value"] for x in ids if x["type"]=="doi" and x["value"]]
    raw += [value(x) for x in children(art,"ELocationID") if attr(x,"EIdType")=="doi" and attr(x,"ValidYN")!="N" and value(x)]
    valid={norm_doi(x) for x in raw}
    status="MISSING" if not raw else "VALID_SINGLE" if len(valid)==1 and None not in valid else "HOLD_CONFLICT_OR_INVALID"
    require(raw==r["doi_raw"] and status==r["doi_status"] and (next(iter(valid)) if status=="VALID_SINGLE" else None)==r["doi"],"DOI mismatch")
    dates=[]
    for parent,path,kind in ((art,"Journal/JournalIssue/PubDate","journal_issue"),(art,"ArticleDate","article_date"),(node,"PubmedData/History/PubMedPubDate","history")):
        for x in nodes([parent],path):
            d={"kind":kind,"attributes":dict(x.attributes.items())}
            d.update({k:get(x,t) for k,t in (("year","Year"),("month","Month"),("day","Day"),("medline_date","MedlineDate"),("season","Season"))})
            dates.append(d)
    require(dates==r["publication_dates"],"date evidence mismatch")
    journal={d["year"] for d in dates if d["kind"]=="journal_issue" and re.fullmatch("[0-9]{4}",d["year"] or "")}
    electronic=sorted(d["year"] for d in dates if d["kind"]=="article_date" and d["attributes"].get("DateType","").lower()=="electronic" and re.fullmatch("[0-9]{4}",d["year"] or ""))
    canonical=next(iter(journal)) if len(journal)==1 else electronic[0] if not journal and electronic else None
    basis="journal_issue_explicit_year" if canonical and journal else "electronic_article_year" if canonical else "NOT_VERIFIED"
    supported={d["year"] for d in dates if d["kind"]!="history" or d["attributes"].get("PubStatus") in ("epublish","ppublish","aheadofprint")}
    require(canonical==r["canonical_year"] and basis==r["canonical_year_basis"] and (canonical in r["search_years"] if canonical else None)==r["canonical_year_in_search"] and set(r["search_years"]).issubset(supported)==r["search_years_explicitly_supported"],"date policy mismatch")
    aa=nodes([art],"AuthorList/Author")
    require(len(aa)==len(r["authors"]),"author count mismatch")
    for i,(a,record) in enumerate(zip(aa,r["authors"]),1):
        aff=[value(x) for x in nodes([a],"AffiliationInfo/Affiliation") if value(x)]
        expected={"position":i,"last_name":get(a,"LastName"),"fore_name":get(a,"ForeName"),"initials":get(a,"Initials"),"collective_name":get(a,"CollectiveName"),"identifiers":[{"source":attr(x,"Source"),"value":value(x)} for x in children(a,"Identifier")],"affiliations":aff,"skku_explicit_phrase":any(re.search(r"\bsung\s*kyun\s*kwan\s+university\b",s,re.I) for s in aff)}
        require(expected==record,"author evidence mismatch")
    author_list=one(art,"AuthorList")
    require((author_list is not None and attr(author_list,"CompleteYN")=="Y")==r["author_list_complete"],"author completeness mismatch")
    require(("EXPLICIT_SKKU_PHRASE" if any(a["skku_explicit_phrase"] for a in r["authors"]) else "NOT_VERIFIED")==r["affiliation_status"],"affiliation status mismatch")
    require([value(x) for x in nodes([art],"PublicationTypeList/PublicationType")]==r["publication_types"],"publication type mismatch")

def audit_pilot(z):
    manifest=json.loads(z.read("report.json")); raw=z.read("publications.jsonl")
    require(sha(raw)==JSONL_SHA==manifest["output_sha256"],"JSONL SHA mismatch")
    require(manifest["status"]=="PILOT_METADATA_STAGED" and manifest["production_promoted"] is False and manifest["independently_verified"]==0,"manifest state")
    rows=[json.loads(l) for l in raw.splitlines()]
    byid={r["pmid"]:r for r in rows}
    require(len(rows)==len(byid)==40,"PMID cardinality")
    seen=[]; names=set()
    for batch in manifest["raw_batches"]:
        name=batch["name"]; require(name not in names and re.fullmatch(r"batch_\d{2}\.xml",name),"batch name");names.add(name)
        blob=z.read(name); require(sha(blob)==batch["sha256"],"XML SHA mismatch")
        doc=minidom.parseString(blob)
        require(doc.documentElement.tagName=="PubmedArticleSet","XML root")
        actual=[]
        for n in doc.documentElement.childNodes:
            if n.nodeType!=Node.ELEMENT_NODE: continue
            require(n.tagName=="PubmedArticle","unsupported pilot record")
            p=get(n,"MedlineCitation/PMID")
            require(p in byid and p not in seen and p not in actual,"unexpected PMID")
            verify_record(n,byid[p]); actual.append(p)
        require(set(actual)==set(batch["requested_pmids"]) and len(actual)==len(batch["requested_pmids"]),"batch request mismatch")
        seen.extend(batch["requested_pmids"])
    require(len(names)==4 and set(z.namelist())==names|{"report.json","publications.jsonl"},"extra/missing artifact files")
    require(seen==[r["pmid"] for r in rows],"output order mismatch")
    require(manifest["requested"]==manifest["returned"]==manifest["article_metadata"]==len(rows) and manifest["book_hold"]==0,"manifest counts")
    require(manifest["author_rows"]==sum(len(r["authors"]) for r in rows),"manifest author count")
    for key in ("doi_status","affiliation_status"):
        require(manifest[key]==dict(Counter(r[key] for r in rows)),"manifest "+key)
    require(manifest["strata"]==dict(Counter(r["sample_stratum"] for r in rows)),"manifest strata")
    require(manifest["abstract_present"]==sum(bool(r["abstract_sections"]) for r in rows),"manifest abstracts")
    require(manifest["canonical_year_present"]==sum(r["canonical_year"] is not None for r in rows),"manifest years")
    require(manifest["canonical_year_in_search"]==sum(r["canonical_year_in_search"] is True for r in rows),"manifest year membership")
    require(manifest["date_support_by_stratum"]=={s:dict(Counter(str(r["search_years_explicitly_supported"]) for r in rows if r["sample_stratum"]==s)) for s in manifest["strata"]},"manifest date support")
    return rows

def compare(rows,old):
    idx=defaultdict(set)
    for i,o in enumerate(old):
        for typ,fn in (("doi",norm_doi),("pmid",norm_pmid)):
            v=fn(o.get(typ))
            if v: idx[(typ,v)].add(i)
    result=[]
    for r in rows:
        hits={typ:idx.get((typ,fn(r.get(typ))),set()) for typ,fn in (("doi",norm_doi),("pmid",norm_pmid))}
        candidates=set().union(*hits.values())
        status="NO_IDENTIFIER_MATCH_IN_20"
        if len(candidates)>1: status="HOLD_MULTIPLE_CATALOG_MATCHES"
        elif len(candidates)==1:
            o=old[next(iter(candidates))]
            conflict=any(fn(r.get(k)) and fn(o.get(k)) and fn(r[k])!=fn(o[k]) for k,fn in (("doi",norm_doi),("pmid",norm_pmid)))
            status="HOLD_IDENTIFIER_OR_TITLE_CONFLICT" if conflict or not title_key(r.get("title")) or title_key(r.get("title"))!=title_key(o.get("title")) else "EXACT_ID_AND_TITLE_MATCH"
        result.append({"pmid":r["pmid"],"doi":r["doi"],"status":status,"matched_catalog_ids":[old[i]["paper_id"] for i in sorted(candidates)],"matched_by":[k for k,v in hits.items() if v]})
    return result

def run(pilot,catalog,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","production_promoted":False,"independent_external_verification":False}
    try:
        with read_zip(pilot,PILOT_SHA) as z: rows=audit_pilot(z)
        with read_zip(catalog,CATALOG_SHA) as z,tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"catalog.sqlite";p.write_bytes(z.read("catalog.sqlite"))
            db=sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True)
            try:
                require(db.execute("PRAGMA integrity_check").fetchone()[0]=="ok","catalog integrity")
                db.row_factory=sqlite3.Row
                old=[dict(r) for r in db.execute("SELECT paper_id,doi,pmid,title,promotion FROM publications ORDER BY paper_id")]
                require(len(old)==20 and not any(r["promotion"] for r in old),"catalog staging state")
            finally: db.close()
        matches=compare(rows,old)
        require(len({r["doi"] for r in rows})==40 and all(r["doi"] for r in rows),"pilot DOI duplicate/missing")
        summary=dict(Counter(r["status"] for r in matches))
        exact=summary.get("EXACT_ID_AND_TITLE_MATCH",0)
        holds=sum(v for k,v in summary.items() if k.startswith("HOLD"))
        outp=out/"identifier_comparison.jsonl"
        outp.write_text("".join(json.dumps(r,sort_keys=True)+"\n" for r in matches),encoding="utf8")
        report.update(status="READBACK_AND_LOCAL_JOIN_COMPLETE" if not holds else "HOLD_MATCH_CONFLICTS",audited_articles=len(rows),audited_authorships=sum(len(r["authors"]) for r in rows),catalog_records=len(old),match_status=summary,exact_matches=exact,unresolved=holds,combined_identifier_distinct_staging_count=len(rows)+len(old)-exact if not holds else None,catalog_pmid_present=sum(bool(norm_pmid(r["pmid"])) for r in old),catalog_doi_present=sum(bool(norm_doi(r["doi"])) for r in old),comparison_sha256=sha(outp.read_bytes()),scope="Local pinned catalog only; no live OpenAlex lookup, no title-only matching, no identity promotion.")
    except Exception as exc: report["error"]=type(exc).__name__+": "+str(exc)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="READBACK_AND_LOCAL_JOIN_COMPLETE"

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("pilot","catalog","out"): p.add_argument("--"+n,required=True)
    a=p.parse_args();raise SystemExit(0 if run(a.pilot,a.catalog,a.out) else 1)
