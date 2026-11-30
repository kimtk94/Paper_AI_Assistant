"""Conservative PubMed author evidence inventory; never merge people by name."""
import argparse, collections, csv, json, re, sqlite3, tempfile, unicodedata
from pathlib import Path
from pubmed_scaleout import checked_zip, sha, file_sha
from audit_pubmed_readback import require

ARCHIVE_SHA="7f15e7a8fa8ebb1c6e134183e718437f17e45c8b10cb418d66651cc784910086"
DB_SHA="f30f396806063b289151ad7e46bc39fd0b32c8c784aa95e60841fc7924332e9a"
SKKU=re.compile(r"\b(?:sung\s*kyun\s*kwan)\s+university\b",re.I)

def orcid(value):
    if not isinstance(value,str):return None
    s=re.sub(r"^https?://orcid\.org/","",value.strip(),flags=re.I).upper()
    if not re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]",s):return None
    t=0
    for c in s.replace("-","")[:-1]:t=(t+int(c))*2
    v=(12-t%11)%11
    return s if s[-1]==("X" if v==10 else str(v)) else None

def namekey(name):
    return " ".join(unicodedata.normalize("NFKC",name or "").casefold().split())

def classify(rows):
    evidence=[]; groups=collections.defaultdict(list)
    for paper,ordinal,name,aff,ids,explicit,scope in rows:
        affiliations=json.loads(aff)
        require(isinstance(affiliations,list),"affiliation layout")
        actual=any(isinstance(x,str) and SKKU.search(x) for x in affiliations)
        require(actual==bool(explicit),"source affiliation disagreement")
        raw=[x.get("value") for x in json.loads(ids) if str(x.get("source","")).upper()=="ORCID"]
        normalized={orcid(x) for x in raw}
        valid=normalized-{None}
        oid=next(iter(valid)) if len(valid)==1 and None not in normalized else None
        status="NO_ORCID" if not raw else "HOLD_INVALID_ORCID" if None in normalized else "HOLD_MULTIPLE_ORCID" if len(valid)!=1 else "ORCID_SOURCE_CANDIDATE"
        item=dict(paper_id=paper,ordinal=ordinal,raw_name=name,explicit_skku=int(actual),scope_status=scope,orcid=oid,identity_status=status)
        evidence.append(item)
        if oid:groups[oid].append(item)
    candidates=[]
    for oid,items in sorted(groups.items()):
        names={namekey(x["raw_name"]) for x in items}
        papers=[x["paper_id"] for x in items]
        conflict=len(names)!=1 or "" in names or len(set(papers))!=len(papers)
        skku=[x for x in items if x["explicit_skku"]]
        inscope=[x for x in skku if x["scope_status"].startswith("IN_SCOPE")]
        status="HOLD_ORCID_NAME_OR_PAPER_CONFLICT" if conflict else "ORCID_SOURCE_CANDIDATE"
        if conflict:
            for x in items:x["identity_status"]=status
        candidates.append(dict(orcid=oid,identity_status=status,author_occurrences=len(items),unique_papers=len(set(papers)),skku_occurrences=len(skku),skku_papers=len({x["paper_id"] for x in skku}),in_scope_skku_papers=len({x["paper_id"] for x in inscope})))
    return evidence,candidates

def write_csv(path,rows,fields):
    with path.open("x",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def run(archive,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp,checked_zip(archive,ARCHIVE_SHA) as z:
        m=json.loads(z.read("report.json"));raw=z.read("staging_date_qc_9988.sqlite")
        require(m["status"]=="DATE_QC_9988_STAGING" and not m["production_promoted"] and sha(raw)==DB_SHA==m["sqlite_sha256"],"input provenance")
        p=Path(tmp)/"source.sqlite";p.write_bytes(raw)
        with sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
            require(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and not db.execute("PRAGMA foreign_key_check").fetchall(),"input integrity")
            rows=db.execute("""SELECT a.paper_id,a.ordinal,a.raw_name,a.published_affiliation_json,e.identifiers_json,e.explicit_skku_phrase,q.scope_status
            FROM authorships a JOIN pubmed_author_evidence e USING(paper_id,ordinal)
            JOIN publication_date_qc q USING(paper_id) ORDER BY a.paper_id,a.ordinal""").fetchall()
            require(len(rows)==234995,"author evidence count")
            require(db.execute("SELECT count(*) FROM researchers").fetchone()[0]==267,"prior researcher count")
        evidence,candidates=classify(rows)
        require(file_sha(p)==DB_SHA,"source modified")
    write_csv(out/"author_evidence.csv",evidence,["paper_id","ordinal","raw_name","explicit_skku","scope_status","orcid","identity_status"])
    write_csv(out/"orcid_candidates.csv",candidates,["orcid","identity_status","author_occurrences","unique_papers","skku_occurrences","skku_papers","in_scope_skku_papers"])
    skku=[x for x in evidence if x["explicit_skku"]]
    report=dict(status="AUTHOR_EVIDENCE_STAGING",author_occurrences=len(evidence),explicit_skku_occurrences=len(skku),explicit_skku_papers=len({x["paper_id"] for x in skku}),occurrence_status=dict(collections.Counter(x["identity_status"] for x in evidence)),skku_occurrence_status=dict(collections.Counter(x["identity_status"] for x in skku)),unique_orcid_candidates=len(candidates),skku_orcid_candidates=sum(x["skku_occurrences"]>0 for x in candidates),skku_nonconflicting_orcid_candidates=sum(x["skku_occurrences"]>0 and x["identity_status"]=="ORCID_SOURCE_CANDIDATE" for x in candidates),candidate_status=dict(collections.Counter(x["identity_status"] for x in candidates)),prior_researcher_source_ids=267,faculty_confirmed=0,identity_merges=0,external_verification=False,production_promoted=False,source_sha256=DB_SHA)
    for name in ("author_evidence.csv","orcid_candidates.csv"):report[name+"_sha256"]=file_sha(out/name)
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf-8")
    print(json.dumps(report,sort_keys=True))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",required=True);p.add_argument("--out",required=True)
    a=p.parse_args();run(a.archive,a.out)
