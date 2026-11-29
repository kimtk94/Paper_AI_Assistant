"""Independent Crossref metadata check. Never infer affiliation from hospital name."""
import argparse
import collections
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from pilot import doi_norm

ROR = "04q78tk20"
SKKU = re.compile(r"(?<!\w)sung[\s-]*kyun[\s-]*kwan\s+university(?!\w)|성균관대학교", re.I)

def explicit_affiliation(message):
    evidence = []
    for author in message.get("author", []):
        for aff in author.get("affiliation", []):
            name = aff.get("name", "")
            identifiers = aff.get("id", [])
            if not isinstance(identifiers, list):
                identifiers = []
            if SKKU.search(name) or any(
                isinstance(i, dict) and str(i.get("id", "")).rstrip("/").lower()
                in (ROR, "https://ror.org/" + ROR) for i in identifiers
            ):
                evidence.append({"name": name, "given": author.get("given"),
                                 "family": author.get("family"), "orcid": author.get("ORCID")})
    return evidence

def verify(row, message):
    doi = doi_norm(row.get("doi"))
    actual = doi_norm(message.get("DOI"))
    evidence = explicit_affiliation(message)
    if not doi or doi != actual:
        status = "DOI_MISMATCH"
    elif evidence:
        status = "CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH"
    else:
        status = "CROSSREF_DOI_MATCH_AFFILIATION_NOT_VERIFIED"
    return {"paper_id": row["paper_id"], "doi": doi, "crossref_doi": actual,
            "status": status, "affiliation_evidence": evidence,
            "source_url": "https://api.crossref.org/works/" + urllib.parse.quote(doi or "", safe=""),
            "checked_at": dt.datetime.now(dt.timezone.utc).isoformat()}

def fetch(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SKKU-Paper-QC/0.1 (research metadata pilot)"})
            with urllib.request.urlopen(req, timeout=20) as response:
                return json.load(response)["message"]
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
            if error.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
            delay = error.headers.get("Retry-After", "5")
            time.sleep(min(60, int(delay)) if delay.isdigit() else 5)
        except (TimeoutError, urllib.error.URLError):
            if attempt == 2:
                raise
            time.sleep(5 * (attempt + 1))

def run(input_path, out):
    rows = [json.loads(line) for line in input_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not rows:
        raise ValueError("Empty pilot")
    out.mkdir(parents=True, exist_ok=False)
    raw, results = [], []
    for row in rows:
        doi = doi_norm(row.get("doi"))
        base = {"paper_id": row["paper_id"], "doi": doi,
                "checked_at": dt.datetime.now(dt.timezone.utc).isoformat()}
        if not doi:
            results.append(dict(base, status="NO_VALID_DOI"))
            continue
        try:
            message = fetch(doi)
            raw.append({"doi": doi, "message": message})
            results.append(verify(row, message) if message is not None else dict(base, status="CROSSREF_NOT_FOUND"))
        except (OSError, ValueError, KeyError) as error:
            results.append(dict(base, status="SOURCE_ERROR", error_type=type(error).__name__))
        time.sleep(1)
    for name, records in (("raw_crossref.jsonl", raw), ("independent_qc.jsonl", results)):
        with (out / name).open("w", encoding="utf-8") as f:
            for record in records:
                f.write(json.dumps(record, ensure_ascii=False) + "\n")
    counts = collections.Counter(r["status"] for r in results)
    summary = {"input": len(rows), "status_counts": dict(counts),
               "independent_doi_affiliation_matches": counts["CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH"],
               "independent_doi_matches": counts["CROSSREF_DOI_AND_EXPLICIT_AFFILIATION_MATCH"] + counts["CROSSREF_DOI_MATCH_AFFILIATION_NOT_VERIFIED"],
               "fulltext_reviewed": 0, "source_errors": counts["SOURCE_ERROR"]}
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary))
    if counts["SOURCE_ERROR"]:
        raise SystemExit("Partial source failure; preserve evidence and retry before promotion")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.input, args.out)
