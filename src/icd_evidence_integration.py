"""Join literature, peer-gap and dataset metadata into actionable review packets.

Automated evidence never upgrades an expert-reviewed gate. Missing sources,
query warnings and true zero hits remain distinct. No novelty or access claims.
"""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
from icd_research_triage import DESIGNS, rank
from icd_triage_queue import prepare

VERSION = "icd-evidence-integration-v1"
REQUIREMENTS = {
    "gwas_eas": ("gwas_eas", "replication_gwas"),
    "pqtl_mr": ("pqtl", "outcome_gwas", "replication_pqtl"),
    "mr_coloc": ("exposure_qtl", "outcome_gwas", "ld_reference"),
    "eqtl_tissue": ("tissue_eqtl", "outcome_gwas"),
    "gwas_single_cell": ("outcome_gwas", "single_cell"),
    "single_cell_spatial": ("single_cell", "spatial", "independent_donors"),
    "olink_biomarker": ("olink_proteomics", "phenotype", "replication_proteomics"),
    "proteomics_metabolomics": ("proteomics", "metabolomics", "matched_samples"),
    "gwas_eur_eas": ("gwas_eur", "gwas_eas", "ancestry_ld"),
    "omics_independent_validation": ("discovery_omics", "replication_omics"),
    "biomarker_prognosis": ("biomarker", "longitudinal_outcomes", "validation_cohort"),
    "drug_target_mr": ("target_qtl", "outcome_gwas", "replication_qtl"),
}
TECH = {
    "gwas_eas": ("gwas",), "pqtl_mr": ("mr", "proteomics"),
    "mr_coloc": ("mr",), "eqtl_tissue": ("transcriptomics",),
    "gwas_single_cell": ("gwas", "single_cell"),
    "single_cell_spatial": ("single_cell", "spatial"),
    "olink_biomarker": ("proteomics",),
    "proteomics_metabolomics": ("proteomics", "metabolomics"),
    "gwas_eur_eas": ("gwas",), "omics_independent_validation": ("proteomics", "transcriptomics", "metabolomics"),
    "biomarker_prognosis": (), "drug_target_mr": ("mr",),
}

def index(rows, fields):
    out = {}
    for r in rows:
        key = tuple(r[f] for f in fields)
        if key in out:
            raise ValueError("duplicate evidence key: " + str(key))
        out[key] = r
    return out

def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def load(path, reader):
    if path is None or not Path(path).is_file():
        return None, {"status": "not_provided"}
    data = reader(path)
    return data, {"status": "loaded", "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}

def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def count(v):
    if v is None or v == "":
        return None
    n = int(v)
    if n < 0:
        raise ValueError("negative count")
    return n

def evidence_join(rows, literature=(), gwas=(), geo=(), targets=(), pqtl=(), gaps=()):
    abstracts = index(literature, ("code", "question"))
    genetic = index(gwas, ("code",))
    expression = index(geo, ("code",))
    target = index(targets, ("code",))
    peer = index(gaps, ("code", "technology"))
    queue = prepare(rows)
    packets = []
    for row in queue:
        code, q = row["code"], row["question"]
        lit = abstracts.get((code, q))
        gw = genetic.get((code,))
        ge = expression.get((code,))
        ot = target.get((code,))
        matches = [peer[(code, t)] for t in TECH[q] if (code, t) in peer]
        supported = [r["technology"] for r in matches if r.get("sensitivity") == "same_chapter_supported" and r.get("status") == "candidate_gap"]
        literature_status = "not_screened"
        overlap = None
        sampled = None
        if lit is not None:
            if lit.get("status") == "request_or_schema_error":
                literature_status = "source_error"
            else:
                sampled = count(lit.get("sampled_papers"))
                overlap = count(lit.get("potential_overlap_papers"))
                literature_status = "manual_overlap_review" if overlap else "manual_scope_review"
        requirements = []
        for name in REQUIREMENTS[q]:
            sources = []
            if "gwas" in name:
                if gw is not None:
                    sources.append({"source": "GWAS Catalog", "status": gw.get("gwas_status"),
                                    "metadata_hits": count(gw.get("gwas_studies")),
                                    "summary_stats_reported": count(gw.get("summary_stats_reported"))})
            if "qtl" in name and pqtl:
                sources.append({"source": "pQTL registry", "status": "registry_only",
                                "entries": len(pqtl), "independent_cohorts_verified": 0})
            if any(t in name for t in ("omics", "eqtl", "single_cell", "spatial", "olink", "proteomics", "metabolomics")) and ge is not None:
                sources.append({"source": "GEO", "status": ge.get("status"), "metadata_hits": count(ge.get("count")),
                                "sampled_accessions": [s["accession"] for s in ge.get("sampled_series", [])]})
            if name == "target_qtl" and ot is not None:
                sources.append({"source": "Open Targets", "status": ot.get("status"), "causal_targets_verified": 0})
            requirements.append({"role": name, "status": "unverified", "metadata": sources,
                                 "required_review": ["phenotype", "population", "assay_or_trait", "sample_size", "access_terms", "download", "participant_overlap"]})
        # No metadata-based gate promotion: rank() receives the original conservative queue.
        actions = ["verify_ICD_mapping", "verify_same_scope_peer_gap", "review_focused_and_broad_literature",
                   "confirm_question_specific_dataset_access", "assess_participant_overlap",
                   *["check_" + k for k in DESIGNS[q][2]]]
        packets.append({"code": code, "label": row["label"], "question": q,
                        "literature_status": literature_status, "sampled_papers": sampled,
                        "potential_overlap_papers": overlap, "peer_gap_technology_candidates": supported,
                        "requirements": requirements, "review_actions": actions,
                        "metadata_sources_present": sorted({s["source"] for r in requirements for s in r["metadata"]}),
                        "status": "hold", "novelty_validated": False, "dataset_access_verified": False})
    result = rank(queue)
    packets.sort(key=lambda r: (-bool(r["peer_gap_technology_candidates"]), -len(r["metadata_sources_present"]),
                                r["literature_status"] == "not_screened", r["code"], r["question"]))
    return {"version": VERSION, "review_packets": packets, "triage": result,
            "summary": {"candidates": len(packets), "literature_screened": sum(p["literature_status"].startswith("manual_") for p in packets),
                        "with_peer_gap_metadata": sum(bool(p["peer_gap_technology_candidates"]) for p in packets),
                        "with_dataset_metadata": sum(bool(p["metadata_sources_present"]) for p in packets),
                        "dataset_roles": sum(len(p["requirements"]) for p in packets),
                        "review_ready": result["summary"]["review_ready"],
                        "validated_novelty_claims": 0, "verified_dataset_access": 0}}

def selftest():
    assert set(REQUIREMENTS) == set(TECH) == set(DESIGNS)
    row = {"code": "J45", "label": "Asthma", "question": "pqtl_mr", "status": "candidate_query_only",
           "intersection": "0", "recent_total": "100", "snapshot_date": "2026-12-09"}
    lit = [{"code": "J45", "question": "pqtl_mr", "sampled_papers": 10, "potential_overlap_papers": 1}]
    gwas = [{"code": "J45", "gwas_status": "source_unavailable", "gwas_studies": None}]
    r = evidence_join([row], literature=lit, gwas=gwas, pqtl=[{"resource": "fixture"}])
    p = r["review_packets"][0]
    assert p["literature_status"] == "manual_overlap_review"
    assert p["requirements"][1]["metadata"][0]["metadata_hits"] is None
    assert r["summary"]["review_ready"] == 0 and r["summary"]["verified_dataset_access"] == 0
    assert r["triage"]["candidates"][0]["final_score"] is None
    assert evidence_join([row])["review_packets"][0]["literature_status"] == "not_screened"
    try:
        evidence_join([row, row])
    except ValueError:
        pass
    else:
        raise AssertionError("duplicate accepted")
    print("evidence integration selftest passed")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--counts")
    p.add_argument("--output")
    for name in ("literature", "gwas", "geo", "targets", "pqtl", "gaps"):
        p.add_argument("--" + name)
    a = p.parse_args()
    if a.selftest:
        return selftest()
    if not a.counts or not a.output:
        p.error("counts and output required")
    rows, provenance = load(a.counts, read_csv)
    if rows is None or not rows:
        raise ValueError("missing candidate input")
    data = {}
    sources = {"counts": provenance}
    for name in ("literature", "gwas", "geo", "targets", "pqtl", "gaps"):
        values, source = load(getattr(a, name), read_csv if name in ("gwas", "gaps") else read_json)
        data[name] = values or []
        sources[name] = source
    result = evidence_join(rows, **data)
    result["source_provenance"] = sources
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    (out / "integrated_review.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result["summary"]))
    assert result["summary"]["review_ready"] == 0

if __name__ == "__main__":
    main()
