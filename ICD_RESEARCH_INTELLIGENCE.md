# ICD Research Intelligence — phase 1
Purpose: map worldwide PubMed publication activity across WHO ICD-10 2019 three-character categories, then identify research gaps after mapping and feasibility validation. No change to Master_Degree IS/CKD decisions.

## Execution
- PR: 12 seed categories × 18 queries = 216 planned queries.
- Manual workflow dispatch after merge: all categories × 4 queries, eight shards, max two concurrent jobs.
- Outputs: manifest with WHO archive SHA256; raw JSONL with exact queries, timestamp, translated query and warnings; CSV and JSON coverage summary.
- Date windows: lifetime through snapshot, 2016–2020, 2021–2025, 2026 YTD. Pilot also annual 2021–2025 and nine technology filters.
- Non-disease/special chapters remain in inventory but flagged, not silently removed.
- All counts are overlapping PubMed search hits, not unique publications across ICD codes. Seed mapping is candidate only. Title-only matches may substantially undercount broad categories. A zero hit is not proof of a research gap. API errors remain missing, not zero.
- Raw source and results should be archived in Google Drive after verification; GitHub Actions artifacts are temporary. No credentials or patient data in Git.
- Resume supported by same-snapshot raw JSONL checkpoint locally; Actions cross-run resume not yet wired.
- Do not sum category counts to estimate chapter total; use deduplicated PMID sets or validated chapter queries in later work.
- Do not use partial 2026 totals as a complete annual trend.

## Task registry
| ID | Task | Dependency | Gate |
|---|---|---|---|
| ICD01 | WHO category inventory | none | 22 chapters, source checksum, all seed codes |
| ICD02 | Query generator | ICD01 | exact query trace, candidate labels |
| ICD03 | Pilot literature counts | ICD02 | 216 query results, warnings audited |
| ICD04 | Full provisional counts | ICD03 | all category rows, no missing requests |
| ICD05 | ICD-MeSH/UMLS crosswalk | ICD01 | versioned mapping, manual precision/recall audit |
| ICD06 | Annual and omics expansion | ICD05 | validated queries, date windows |
| ICD07 | PubMed ID dedup and country analysis | ICD05 | no cross-code double counting |
| ICD08 | GWAS/GEO/Open Targets/clinical trial mapping | ICD05 | source provenance and availability |
| ICD09 | Burden and research gap scoring | ICD06/08 | burden crosswalk and uncertainty |
| ICD10 | Drive durable archive and dashboard | ICD03 | readback and run lineage |

The first PR implements ICD01–04 execution scaffolding only. Scientific mapping, live API coverage, Drive storage and novelty scoring require separate gates.
