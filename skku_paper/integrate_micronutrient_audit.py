"""Integrate pinned evidence; never equate supplement arithmetic with raw GWAS replication."""
import hashlib,json,sys,zipfile
from pathlib import Path
PINS={82:'9d6a2b13eb432175b3431b4904ec714bc749460d3838d1a000a2519d0c25732f',83:'c42db4fc6cd6e1b83d392bf017dba402587270ce5a87d82b7014c978cce511f5',84:'6fe60c268651a63c5ccc1016e21cf7c570042afe5ac366662c05709bd4ac524c',85:'be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf',86:'18c79f3fbcd171f43800ca887da104a7b0350fceeecd720e57ffab296e01b974',87:'6962f94f66b30aa62b36c61fcf88fa04bd2d3c7bf8e3adfde5cfadb0ab3b857e',88:'59e7f75df618eaf33bd3227a688ca6777805c8a90293cfa19cad1c98c2bf44e6',89:'67fc610c12c741b8ac19a9110f4e35637834e3d759c08d1cc79e6ccfdd4c7775',90:'e9848d9a9e2b3c9ce190e30404adef23e671e568d50b2a19b53b5d47563fc36b'}
NAMES={85:'mr_results',86:'recomputed_mr',87:'sensitivity',88:'weighted_median',89:'presso_audit',90:'distortion'}
def sha(b):return hashlib.sha256(b).hexdigest()
def require(x,m):
    if not x:raise ValueError(m)
def key(r):return tuple(r['key']) if 'key' in r else tuple(r[k] for k in ('exposure','outcome','cohort'))
def run(src,out):
    reports={}; tables={}
    for n,d in PINS.items():
        p=src/f'pr{n}.zip';require(sha(p.read_bytes())==d,f'PR {n} SHA')
        with zipfile.ZipFile(p) as z:
            require(z.testzip() is None,f'PR {n} CRC');r=json.loads(z.read('report.json'));reports[n]=r
            if n==84:require(sha(z.read('12916_2023_3018_MOESM2_ESM.xlsx'))==r['supplement_sha256'],'XLSX SHA')
            if n==85:
                for name,meta in r['files'].items():
                    raw=z.read(name+'.jsonl');require(sha(raw)==meta['sha256'] and len(raw.splitlines())==meta['rows'],name)
            if n in NAMES:
                raw=z.read(NAMES[n]+'.jsonl');expected=r['files'][NAMES[n]]['sha256'] if n==85 else r['row_sha256'];require(sha(raw)==expected,'inner SHA')
                rows=[json.loads(l) for l in raw.splitlines()];tables[n]={key(x):x for x in rows};require(len(rows)==len(tables[n]),'duplicate keys')
    base=tables[85];require(len(base)==672 and set(base)==set(tables[86])==set(tables[87]),'base coverage')
    require(set(tables[88])=={k for k,r in base.items() if r['values'][13]!='NA'},'WM coverage')
    require(set(tables[89])=={k for k,r in base.items() if r['values'][26]!='NA'},'PRESSO coverage')
    require(set(tables[90])=={k for k,r in tables[89].items() if r['reported_outlier_count']>0},'distortion coverage')
    rows=[]
    for k,r in base.items():
        matches={str(n):tables[n].get(k) for n in NAMES if n!=85}
        for n,m in matches.items():
            if m is not None:require(m['source_row']==r['source_row'] and m['nsnp']==r['values'][6],f'lineage {n} {k}')
        rows.append(dict(key=k,source_row=r['source_row'],nsnp=r['values'][6],published=r,analyses=matches))
    rubric=[(15,'novelty','HOLD','Global prior-art review incomplete'),(15,'design','PARTIAL','Two-sample and consortium analyses reported; cohort overlap unverified'),(20,'statistics','PARTIAL','Primary estimates agree; stochastic uncertainty and clump units unresolved'),(15,'data','PARTIAL','Supplement pinned; raw GWAS and accessions unverified'),(15,'reproducibility','PARTIAL','Published summary calculations audited; historical software and raw GWAS unavailable'),(10,'independent_validation','PARTIAL','Consortium comparisons reported; overlap and independent raw replication unverified'),(10,'followup','PARTIAL','Concrete gaps identified; dataset feasibility and worldwide novelty unverified')]
    out.mkdir(parents=True,exist_ok=False);raw=''.join(json.dumps(x,allow_nan=False)+'\n' for x in rows).encode();(out/'integrated_mr.jsonl').write_bytes(raw)
    review=dict(pmid='37605270',doi='10.1186/s12916-023-03018-y',status='METHODS_VERIFIED',scope='published supplement numerical audit',reporting_guideline='https://www.strobe-mr.org/',strobe_mr_itemwise_review_complete=False,score=None,criteria=[dict(max_points=w,criterion=k,status=s,evidence=e,score=None) for w,k,s,e in rubric],detail_complete=False,independent_raw_gwas_reproduced=False,production_promoted=False)
    (out/'quality_review.json').write_text(json.dumps(review,indent=2)+'\n')
    summary=dict(status='INTEGRATED_EVIDENCE_PASS',archive_count=len(PINS),rows=len(rows),row_sha256=sha(raw),coverage={str(n):len(t) for n,t in tables.items()},source_archives=PINS,reports=reports,score=None,production_promoted=False,independent_raw_gwas_reproduced=False)
    (out/'report.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='reports'},indent=2))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
