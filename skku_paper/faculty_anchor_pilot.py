"""Replay faculty anchors against immutable evidence. No identity merge."""
import argparse, collections, csv, io, json
from pathlib import Path
from pubmed_scaleout import checked_zip, sha, file_sha
from author_evidence_inventory import orcid, write_csv
from audit_pubmed_readback import require

EVIDENCE_SHA="ee629ee3c907c15bc6d2d0f845fdabba9c1882affbd077fae8f65b575bd9adac"
CROSSWALK_SHA="c5d7ce3fff3e19e95c67bd994049feb5c45f76e5d8caf1ce4adf53c974f96605"

def disposition(seed, candidate):
    if seed["decision"]=="REJECT_HOMONYM":return "REJECT_HOMONYM"
    if seed["decision"]!="ANCHOR" or seed["evidence"]!="PUBLISHER_BODY_CHECKED":return "HOLD_EXTERNAL_BODY"
    if candidate["identity_status"]!="ORCID_SOURCE_CANDIDATE":return "HOLD_INTERNAL_CONFLICT"
    return "FACULTY_ORCID_LINK_CANDIDATE"

def run(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    seed=json.loads(Path(a.seed).read_text())
    roster=set(seed["visible_general_roster"])|set(seed["visible_digital_health_roster"])
    require(len(roster)==17 and len(seed["pilot"])==6,"roster pilot scope")
    with checked_zip(a.crosswalk,CROSSWALK_SHA) as z:
        m=json.loads(z.read("report.json"));raw=z.read("source_crosswalk.csv")
        require(m["status"]=="SOURCE_CROSSWALK_STAGING" and sha(raw)==m["crosswalk_sha256"] and m["source_ids"]==267 and not m["identity_merges"],"crosswalk provenance")
        cross=list(csv.DictReader(io.StringIO(raw.decode())))
        require(len(cross)==267,"crosswalk row count")
    with checked_zip(a.evidence,EVIDENCE_SHA) as z:
        m=json.loads(z.read("report.json"))
        require(m["status"]=="AUTHOR_EVIDENCE_STAGING" and not m["production_promoted"],"evidence provenance")
        for f in ("author_evidence.csv","orcid_candidates.csv"):require(sha(z.read(f))==m[f+"_sha256"],"evidence digest")
        candidates={r["orcid"]:r for r in csv.DictReader(io.StringIO(z.read("orcid_candidates.csv").decode()))}
        require(len(candidates)==17662,"candidate count")
        wanted={s["orcid"] for s in seed["pilot"]}
        require(len(wanted)==6 and all(orcid(x)==x for x in wanted),"seed identifier validity")
        occurrences=collections.defaultdict(list)
        for row in csv.DictReader(io.StringIO(z.read("author_evidence.csv").decode())):
            if row["orcid"] in wanted:occurrences[row["orcid"]].append(row)
    results=[];links=[]
    for s in seed["pilot"]:
        oid=s["orcid"];c=candidates[oid];status=disposition(s,c)
        eligible=[r for r in occurrences[oid] if r["explicit_skku"]=="1" and r["scope_status"].startswith("IN_SCOPE")]
        require(len({r["paper_id"] for r in eligible})==int(c["in_scope_skku_papers"]),"scope count")
        result=dict(name=s["name"],orcid=oid,decision=status,official_source=s["official"],publication_source=s["publication"],in_scope_skku_papers=len({r["paper_id"] for r in eligible}),existing_source_ids=sum(r["orcid"]==oid for r in cross),faculty_record_merged=0)
        results.append(result)
        if status=="FACULTY_ORCID_LINK_CANDIDATE":
            for r in eligible:links.append(dict(orcid=oid,paper_id=r["paper_id"],ordinal=r["ordinal"],status=status))
    counts=dict(collections.Counter(r["decision"] for r in results))
    require(counts=={"FACULTY_ORCID_LINK_CANDIDATE":2,"HOLD_INTERNAL_CONFLICT":2,"HOLD_EXTERNAL_BODY":1,"REJECT_HOMONYM":1},"pilot replay mismatch")
    require(len(links)==22 and len({(r["orcid"],r["paper_id"]) for r in links})==22,"link count")
    write_csv(out/"faculty_anchor_review.csv",results,list(results[0]))
    write_csv(out/"faculty_paper_link_candidates.csv",links,list(links[0]))
    report=dict(status="FACULTY_ANCHOR_PILOT_STAGING",visible_roster_names=17,pilot_faculty=6,publisher_body_anchors=4,decision_counts=counts,candidate_paper_links=len(links),unique_candidate_papers=len({r["paper_id"] for r in links}),identity_merges=0,production_promoted=False,live_external_checks_in_ci=False)
    for f in ("faculty_anchor_review.csv","faculty_paper_link_candidates.csv"):report[f+"_sha256"]=file_sha(out/f)
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8");print(json.dumps(report,sort_keys=True))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("seed","evidence","crosswalk","out"):p.add_argument("--"+n,required=True)
    run(p.parse_args())
