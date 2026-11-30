"""Link verified supplementary audit evidence to reporting topics without score inflation."""
import collections,hashlib,json,sys,zipfile
from pathlib import Path
PINS={
91:"88fa4bc246c9cae731aca16b3c3b2ee5eba2a83243d448eb3a7936f4c24e1082",
92:"d3a4612a5f570f235e09a7532d002f0b112d989f5152b2830ac05920bdcc8ac7",
93:"b55a073eed405e00a03c35b061bedbf34529b19679f70e3b75e69808a9f94ad4",
94:"adc72444341c3485c0fc29e65fd75874e629d4fe51abca699be6d49aa7c893d9",
95:"88db7cdcbe47a4180c597d385a81aa8f7fbc30495188064794352ab801476a6d",
96:"a7f3d129b7aa52a099dee576c064ba23541bf320017ec7603ce384c5231edece",
97:"4965bdb62e002d072582e60c9ba197dd0bf74bb170307d9fa28e2700e520cf99",
98:"e7ea05ce1a711597a3296018ae5a39a7b099b9a011b0fd79db629f5ffbb2401d"}
NAMES={95:"source_rounding",96:"vitamin_e_stage",97:"vitamin_e_exclusion",98:"folate_r2"}
def sha(b):return hashlib.sha256(b).hexdigest()
def run(src,out):
    reports={}; checks=0
    for n,h in PINS.items():
        p=src/f"pr{n}.zip";assert sha(p.read_bytes())==h
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None
            r=json.loads(z.read("report.json"));reports[n]=r
            expected={}
            if n==91:expected={"integrated_mr.jsonl":r["row_sha256"]}
            if n==92:
                expected={"author_supplement.docx":r["author_checklist_sha256"]}
                review=json.loads(z.read("review.json"))
            if n==94:expected={k+".jsonl":v["sha256"] for k,v in r["files"].items()}
            if n in NAMES:expected={NAMES[n]+".jsonl":r["output_sha256"]}
            for name,h in expected.items():
                assert sha(z.read(name))==h;checks+=1
    assert checks==9 and reports[91]["rows"]==672
    assert reports[93]["source_archive_sha256"]==PINS[92]
    assert reports[95]["input_sha256"]==PINS[94]
    assert reports[94]["snp_f_matches"]==55 and reports[94]["snp_r2_matches"]==55
    assert reports[95]["rounding_compatible"]==reports[95]["source_p_matches"]==6
    assert reports[96]["reported_n"]==5006 and reports[96]["combined_nominal_n"]==7781
    assert reports[97]["counts"]["nominal_lost"]==2 and reports[97]["counts"]["blocked"]==9
    assert reports[98]["published_r2"]=="Fig" and reports[98]["published_numeric_r2"] is None
    assert all(r["score"] is None for r in reports.values())
    links={
    4:[(96,"Vitamin E nominal sample-stage inconsistency; SNP-specific N unresolved"),(98,"Folate discovery-stage beta and P transcription; raw data unverified")],
    6:[(91,"672 supplementary MR comparisons audited"),(94,"55 F/R2 arithmetic matches"),(98,"Original Folate Fig cell; computed R2 kept separate")],
    7:[(94,"Two rounded-F weak candidates"),(95,"Six reported P values compatible with source precision; source values manually transcribed")],
    10:[(96,"N=5006 versus nominal 7781; actual SNP-specific N unknown"),(93,"Author missing-data N/A locator requires reconciliation with 67 unavailable triples")],
    12:[(94,"55 F/R2 and 14 exposure mean F calculations"),(95,"Six rounding-compatible P flags"),(96,"P-derived Z squared diagnostic is conditional, not corrected F")],
    13:[(91,"Published sensitivity outputs audited"),(97,"48 exclusion scenarios, 39 calculable, 9 blocked, 11 direction flips, 2 nominal signals lost")],
    15:[(96,"Sample-stage discrepancy remains"),(97,"Single retained SNP cannot support Egger or median diagnostics"),(98,"Author intended R2 and LD unknown")],
    16:[(97,"Nominal significance loss does not establish absence of causal effect")],
    19:[(91,"Supplementary numerical reproduction is not raw GWAS replication"),(95,"Manual source transcription; historical software and unrounded data not verified")]}
    items=[]
    author={x["id"]:x for x in reports[93]["items"]}
    for x in review["items"]:
        i=x["id"];a=author[i];assert a["review_status"]==x["status"]
        items.append(dict(id=i,topic=x["topic"],reporting_status=x["status"],prior_evidence=x["evidence"],author_table_row=a["author_table_row"],author_na_subitem_group=a["author_na_subitem_group"],new_evidence=[dict(pr=n,note=t) for n,t in links.get(i,[])],subitem_compliance_verified=False,scientific_score=None))
    assert len(items)==20 and len({x["id"] for x in items})==20
    counts=dict(collections.Counter(x["reporting_status"] for x in items));assert counts=={"REPORTED":9,"PARTIAL":11}
    rubric=[("novelty",15,"HOLD",[91]),("design",15,"PARTIAL",[93,96,98]),("statistics",20,"PARTIAL",[91,94,95,97,98]),("data",15,"PARTIAL",[94,95,96,98]),("reproducibility",15,"PARTIAL",[91,94,97,98]),("independent_validation",10,"HOLD",[91,96]),("followup",10,"PARTIAL",[96,97,98])]
    out.mkdir(parents=True,exist_ok=False)
    b="".join(json.dumps(x,sort_keys=True,allow_nan=False)+"\n" for x in items).encode()
    (out/"strobe_evidence.jsonl").write_bytes(b)
    result=dict(status="REPORTING_EVIDENCE_INTEGRATED_SCORE_WITHHELD",pmid="37605270",doi="10.1186/s12916-023-03018-y",archive_count=len(PINS),inner_hash_checks=checks,main_items=20,updated_evidence_items=len(links),counts=counts,source_archives=PINS,criteria=[dict(criterion=k,max_points=w,status=s,evidence_prs=p,score=None) for k,w,s,p in rubric],score=None,subitem_review_complete=False,independent_raw_gwas_reproduced=False,global_novelty_verified=False,production_promoted=False,output_sha256=sha(b))
    (out/"report.json").write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result,indent=2))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
