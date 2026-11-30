"""Read-only source-ID crosswalk. No person merge or faculty claims."""
import argparse,collections,csv,io,json,sqlite3,tempfile
from pathlib import Path
from author_evidence_inventory import orcid,namekey,ARCHIVE_SHA,DB_SHA,write_csv
from pubmed_scaleout import checked_zip,sha,file_sha
from audit_pubmed_readback import require

EVIDENCE_SHA="ee629ee3c907c15bc6d2d0f845fdabba9c1882affbd077fae8f65b575bd9adac"

def crosswalk(researchers,candidates,names):
    normalized=collections.Counter(orcid(o) for _,_,o in researchers if orcid(o))
    result=[]
    for aid,name,raw in researchers:
        oid=orcid(raw);c=candidates.get(oid)
        if not raw:status="NO_ORCID"
        elif not oid:status="HOLD_INVALID_SOURCE_ORCID"
        elif normalized[oid]!=1:status="HOLD_DUPLICATE_SOURCE_ORCID"
        elif not c:status="NO_PUBMED_MATCH"
        elif c["identity_status"]!="ORCID_SOURCE_CANDIDATE":status="HOLD_PUBMED_CONFLICT"
        elif not namekey(name) or names[oid]!={namekey(name)}:status="HOLD_NAME_VARIANT"
        else:status="EXACT_ORCID_NAME_CANDIDATE"
        result.append(dict(source_author_id=aid,orcid=oid,status=status,pubmed_orcid_match=int(c is not None),skku_source_evidence=int(bool(c and int(c["skku_occurrences"])>0)),faculty_confirmed=0,identity_merged=0))
    return result

def run(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    with checked_zip(a.evidence,EVIDENCE_SHA) as z:
        m=json.loads(z.read("report.json"))
        require(m["status"]=="AUTHOR_EVIDENCE_STAGING" and not m["production_promoted"] and not m["identity_merges"] and m["source_sha256"]==DB_SHA,"evidence provenance")
        for name in ("author_evidence.csv","orcid_candidates.csv"):require(sha(z.read(name))==m[name+"_sha256"],"evidence digest")
        cs=list(csv.DictReader(io.StringIO(z.read("orcid_candidates.csv").decode())))
        candidates={r["orcid"]:r for r in cs}
        require(len(cs)==len(candidates)==17662 and all(orcid(k)==k for k in candidates),"candidate coverage")
        names=collections.defaultdict(set);count=0
        for r in csv.DictReader(io.StringIO(z.read("author_evidence.csv").decode())):
            count+=1
            if r["orcid"]:names[r["orcid"]].add(namekey(r["raw_name"]))
        require(count==234995 and set(names)==set(candidates),"occurrence coverage")
    with checked_zip(a.archive,ARCHIVE_SHA) as z,tempfile.TemporaryDirectory() as tmp:
        raw=z.read("staging_date_qc_9988.sqlite")
        require(sha(raw)==DB_SHA==json.loads(z.read("report.json"))["sqlite_sha256"],"database digest")
        p=Path(tmp)/"db.sqlite";p.write_bytes(raw)
        with sqlite3.connect(p.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
            require(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and not db.execute("PRAGMA foreign_key_check").fetchall(),"source integrity")
            researchers=db.execute("SELECT author_id,display_name,orcid FROM researchers ORDER BY author_id").fetchall()
            require(len(researchers)==267,"source count")
        result=crosswalk(researchers,candidates,names)
        require(file_sha(p)==DB_SHA,"source changed")
    write_csv(out/"source_crosswalk.csv",result,["source_author_id","orcid","status","pubmed_orcid_match","skku_source_evidence","faculty_confirmed","identity_merged"])
    counts=dict(collections.Counter(r["status"] for r in result))
    skku=dict(collections.Counter(r["status"] for r in result if r["skku_source_evidence"]))
    require(counts=={"NO_ORCID":60,"NO_PUBMED_MATCH":125,"HOLD_NAME_VARIANT":61,"HOLD_PUBMED_CONFLICT":3,"EXACT_ORCID_NAME_CANDIDATE":18},"local replay mismatch")
    require(skku=={"EXACT_ORCID_NAME_CANDIDATE":11,"HOLD_NAME_VARIANT":1,"HOLD_PUBMED_CONFLICT":2},"SKKU replay mismatch")
    report=dict(status="SOURCE_CROSSWALK_STAGING",source_ids=267,source_orcid_present=207,orcid_overlap=82,skku_orcid_overlap=14,status_counts=counts,skku_status_counts=skku,skku_nonconflicting_candidates=2989,skku_candidates_without_exact_source_link=2978,faculty_confirmed=0,identity_merges=0,external_verification=False,production_promoted=False,crosswalk_sha256=file_sha(out/"source_crosswalk.csv"))
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf-8")
    print(json.dumps(report,sort_keys=True))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("archive","evidence","out"):p.add_argument("--"+n,required=True)
    run(p.parse_args())
