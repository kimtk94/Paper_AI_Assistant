# SKKU paper database pilot
Separate module; no modifications to existing PubMed code or other repositories.
Scope: direct OpenAlex institution I848706, 2020-01-01 through KST run date, all work types. Institution counts_by_year is NOT the denominator; use exact works filter. Related hospital lineage is not direct affiliation.
Raw immutable snapshots: institution.json, population.json, raw_openalex.json; normalized publications.jsonl and summary.json. Null means unknown; OpenAlex matching is not independent verification.
Proposed Drive layout: SKKU_Paper/raw/{source}/{date}/{run_id}/, curated/{table}/{year}/, reports/{date}/, checkpoints/, quarantine/. Drive upload and Sheets sync are not yet implemented.
Schema: Publications (paper_id PK, DOI normalized nullable, PMID, PMCID, title, date, type, journal, OA, citation count, provenance); Researchers (OpenAlex author ID PK, ORCID, identity confidence); Authorships (paper_id, author ordinal, author_id, raw affiliation, institution IDs, corresponding flag); Affiliations (institution ID, ROR, relationship); Departments/Laboratories (verified source and effective dates); Methods/Datasets/Research_Gap/Research_Ideas (paper FK, claim, evidence URL, review status); evaluation scores nullable until full text review; source evidence retained.
Pilot deliberately does not attempt full backfill, cross-source DOI verification, or scheduled writes. Next: cross-check DOI/affiliation with Crossref/PubMed, cursor/checkpoint, storage sync, controlled backfill.

