"""Explicit cohort evidence gates and independent replication assessment.

No automatic access or independence approval from names, accessions, or project IDs.
Pairwise non-overlap requires a documented human-reviewed relationship.
"""
import argparse
import collections
import itertools
import json
import re
from pathlib import Path
from icd_research_triage import DESIGNS

VERSION = "icd-cohort-validation-v1"
FIELDS = ("phenotype", "population", "ancestry", "sample_size", "assay",
          "access_terms", "download", "participant_provenance")

def references(value):
    return isinstance(value, list) and bool(value) and all(
        isinstance(x, str) and bool(x.strip()) for x in value)

def verified(item):
    return (isinstance(item, dict) and item.get("review_status") == "verified"
            and isinstance(item.get("reviewer"), str) and bool(item["reviewer"].strip())
            and references(item.get("references")))

def assess_dataset(dataset, expected_role):
    checks = dataset.get("checks", {})
    missing = []
    if dataset.get("role") != expected_role:
        missing.append("role_mismatch")
    for field in FIELDS:
        if not verified(checks.get(field)):
            missing.append("unverified_" + field)
    if type(dataset.get("sample_size")) is not int or dataset["sample_size"] <= 0:
        missing.append("sample_size_missing")
    if not dataset.get("dataset_id") or not dataset.get("participant_group"):
        missing.append("participant_identity_missing")
    if not dataset.get("source_url", "").startswith("https://"):
        missing.append("source_url_missing")
    download = checks.get("download", {})
    if not re.fullmatch(r"[a-f0-9]{64}", str(download.get("sha256", ""))):
        missing.append("download_hash_missing")
    if download.get("schema_validated") is not True:
        missing.append("download_schema_unverified")
    return {"dataset_id": dataset.get("dataset_id"), "role": expected_role,
            "participant_group": dataset.get("participant_group"),
            "status": "reviewed_dataset" if not missing else "hold", "holds": missing}

def assess_candidate(packet, submitted):
    roles = [r["role"] for r in packet["requirements"]]
    if len(roles) != len(set(roles)):
        raise ValueError("duplicate required role")
    datasets = submitted.get("datasets", [])
    ids = [d.get("dataset_id") for d in datasets]
    if len(ids) != len(set(ids)) or None in ids or "" in ids:
        raise ValueError("duplicate or missing dataset identifier")
    unknown = set(d.get("role") for d in datasets) - set(roles)
    if unknown:
        raise ValueError("unknown dataset roles: " + str(unknown))
    reviews = [assess_dataset(d, d["role"]) for d in datasets]
    usable = [r for r in reviews if r["status"] == "reviewed_dataset"]
    covered = {r["role"] for r in usable}
    holds = ["missing_reviewed_role:" + role for role in roles if role not in covered]
    pairs = {}
    for rel in submitted.get("relationships", []):
        a, b = rel.get("dataset_a"), rel.get("dataset_b")
        if a == b or a not in ids or b not in ids:
            raise ValueError("invalid dataset relationship")
        key = tuple(sorted((a, b)))
        if key in pairs:
            raise ValueError("duplicate relationship")
        if rel.get("relationship") not in ("independent", "overlap", "same_participants", "unknown"):
            raise ValueError("invalid relationship")
        pairs[key] = rel
    independent = []
    for a, b in itertools.combinations(usable, 2):
        key = tuple(sorted((a["dataset_id"], b["dataset_id"])))
        rel = pairs.get(key, {})
        # Only an explicit replication role pairing is eligible. Distinct
        # identifiers and group labels alone never establish independence.
        replication = a["role"].startswith("replication_") or b["role"].startswith("replication_") or a["role"] == "validation_cohort" or b["role"] == "validation_cohort" or a["role"] == "independent_donors" or b["role"] == "independent_donors"
        if (replication and a["participant_group"] != b["participant_group"]
                and rel.get("relationship") == "independent" and verified(rel)
                and rel.get("phenotype_compatible") is True
                and rel.get("assay_compatible") is True):
            independent.append(list(key))
    if not independent:
        holds.append("independent_replication_unverified")
    # The output is a review aid; never changes literature or novelty gates.
    return {"code": packet["code"], "question": packet["question"],
            "required_roles": roles, "reviewed_roles": sorted(covered),
            "datasets": reviews, "reviewed_independent_pairs": independent,
            "holds": holds, "data_review_complete": not holds,
            "novelty_validated": False, "status": "data_review_complete" if not holds else "hold"}

def run(packets, submissions):
    idx = {}
    for s in submissions:
        key = (s["code"], s["question"])
        if key in idx:
            raise ValueError("duplicate submitted candidate")
        idx[key] = s
    seen = set()
    out = []
    for p in packets:
        key = (p["code"], p["question"])
        if key in seen:
            raise ValueError("duplicate review packet")
        seen.add(key)
        if p["question"] not in DESIGNS:
            raise ValueError("unknown question")
        out.append(assess_candidate(p, idx.get(key, {})))
    if set(idx) - seen:
        raise ValueError("submission without corresponding packet")
    return {"version": VERSION, "candidates": out,
            "summary": {"candidate_count": len(out), "held": sum(r["status"] == "hold" for r in out),
                        "data_review_complete": sum(r["data_review_complete"] for r in out),
                        "reviewed_independent_pairs": sum(len(r["reviewed_independent_pairs"]) for r in out),
                        "hold_reasons": dict(collections.Counter(h for r in out for h in r["holds"])),
                        "validated_novelty_claims": 0}}

def selftest():
    p = {"code": "J45", "question": "pqtl_mr",
         "requirements": [{"role": "pqtl"}, {"role": "replication_pqtl"}]}
    assert assess_candidate(p, {})["status"] == "hold"
    def fixture(name, role, group):
        return {"dataset_id": name, "role": role, "participant_group": group,
                "sample_size": 100, "source_url": "https://example.org/" + name,
                "checks": {f: {"review_status": "verified", "reviewer": "fixture",
                               "references": ["fixture"], "sha256": "a"*64,
                               "schema_validated": True} for f in FIELDS}}
    a, b = fixture("a", "pqtl", "g1"), fixture("b", "replication_pqtl", "g2")
    s = {"datasets": [a, b]}
    assert assess_candidate(p, s)["status"] == "hold"
    s["relationships"] = [{"dataset_a": "a", "dataset_b": "b", "relationship": "independent",
                           "review_status": "verified", "reviewer": "fixture", "references": ["fixture"],
                           "phenotype_compatible": True, "assay_compatible": True}]
    assert assess_candidate(p, s)["data_review_complete"]
    b["participant_group"] = "g1"
    assert not assess_candidate(p, s)["data_review_complete"]
    b["participant_group"] = "g2"
    b["checks"]["download"].pop("sha256")
    assert not assess_candidate(p, s)["data_review_complete"]
    print("cohort validation selftest passed")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--input")
    p.add_argument("--submissions")
    p.add_argument("--output")
    a = p.parse_args()
    if a.selftest:
        return selftest()
    if not a.input or not a.output:
        p.error("input and output required")
    packets = json.loads(Path(a.input).read_text(encoding="utf-8"))["review_packets"]
    submissions = json.loads(Path(a.submissions).read_text(encoding="utf-8")) if a.submissions else []
    result = run(packets, submissions)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    (out / "cohort_review.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result["summary"]))

if __name__ == "__main__":
    main()
