"""Validate a bounded manual evidence seed. No claims of live access or reproducibility."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

def require(condition, message):
    if not condition:
        raise ValueError(message)

def main():
    p = argparse.ArgumentParser()
    for key in ("seed", "anchors", "out"):
        p.add_argument("--" + key, required=True)
    a = p.parse_args()
    seed = json.loads(Path(a.seed).read_text(encoding="utf-8"))
    raw = Path(a.anchors).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == seed["faculty_anchor_sha256"], "anchor artifact hash")
    with ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "anchor artifact CRC")
        report = json.loads(z.read("report.json"))
        review = z.read("faculty_anchor_review.csv")
        require(hashlib.sha256(review).hexdigest() == report["faculty_anchor_review.csv_sha256"], "review hash")
        require(report["status"] == "FACULTY_ANCHOR_PILOT_STAGING" and not report["identity_merges"], "anchor status")
        eligible = {r["orcid"]: r["name"] for r in csv.DictReader(io.StringIO(review.decode())) if r["decision"] == "FACULTY_ORCID_LINK_CANDIDATE"}
    rows = seed["records"]
    require(seed["status"] == "STAGING" and not seed["production_promoted"], "staging only")
    require(len(rows) == len({r["doi"] for r in rows}) == 2, "unique DOI scope")
    require(len({r["pmid"] for r in rows}) == 2, "unique PMID scope")
    for r in rows:
        require(eligible.get(r["orcid"]) == r["faculty"], "unanchored faculty")
        require(r["review_status"] == "ABSTRACT_REVIEWED" and r["score"] is None and not r["detail_complete"], "premature review promotion")
        require(r["code_execution"] == "NOT_VERIFIED" and r["staging_membership"] == "NOT_VERIFIED", "unsupported verification")
        require(r["methods"] and all(m["source"].startswith("https://") for m in r["methods"]), "method evidence missing")
        require(all(d["actual_access"] == "NOT_VERIFIED" for d in r["datasets"]), "unsupported access verification")
    ds = {d["name"]: d for r in rows for d in r["datasets"]}
    require(ds["ABCD cohort"]["access"] == "APPLICATION_AND_APPROVAL_REQUIRED", "restricted cohort mislabeled")
    require(ds["Author-provided synthetic demonstration data"]["access"] == "PUBLIC_LINK_REPORTED", "synthetic access classification")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    for name, items in (("methods", [dict(doi=r["doi"], **m) for r in rows for m in r["methods"]]), ("datasets", [dict(doi=r["doi"], **d) for r in rows for d in r["datasets"]])):
        (out / (name + ".jsonl")).write_text("".join(json.dumps(i, sort_keys=True)+"\n" for i in items), encoding="utf-8")
    result = dict(status="METHODS_EVIDENCE_STAGING", papers=len(rows), methods=sum(len(r["methods"]) for r in rows), datasets=len(ds), completed_detailed_reviews=0, verified_data_access=0, code_executions=0, production_promoted=False, live_external_checks_in_ci=False)
    (out / "report.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result))

if __name__ == "__main__":
    main()
