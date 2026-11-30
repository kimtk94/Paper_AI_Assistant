"""Bind assistant abstract assessments to immutable source records and exact pair membership."""
import argparse,collections,json,pathlib,tempfile,zipfile
from qc_overlay_94 import check,sha,fsha
from department_paper_links import extract,ro
from population_orcid_audit import ZIP_SHA as POP_ZIP,DB_SHA as POP_DB
AUDIT_ZIP='66a6c7fea36cc3b138ce5ae8d1af100271c6472504bf0e126076d9adf1563e76'
INTERSECTION_SHA='a3e55c6f3c7dcd73d5829c8c1da12f773098c5ade5ba6da5ce7f8c2fffa9ed76'
QUEUE_SHA='c1f11a302bd11d6d017781163aac0c71f8e5a6cee48dc3cccce6c743a1ac889d'
REGISTRY=pathlib.Path(__file__).with_name('priority_abstract_review.json')
def run(pop,audit,out):
    check(fsha(pop)==POP_ZIP and fsha(audit)==AUDIT_ZIP,'pinned archive hashes')
    with zipfile.ZipFile(audit) as z:
        check(z.testzip() is None,'CRC')
        pairs=z.read('intersections.jsonl');queue=z.read('review_queue.jsonl')
        check(sha(pairs)==INTERSECTION_SHA and sha(queue)==QUEUE_SHA,'artifact data hashes')
        target={r['label']:set(r['pmids']) for r in map(json.loads,pairs.splitlines())}
        sample={r['pmid'] for r in map(json.loads,queue.splitlines())}
    rows=json.loads(REGISTRY.read_text());expected=target['kidney_stroke']|target['stroke_gwas']
    check(len(rows)==len(expected)==4 and {r['pmid'] for r in rows}==expected and len(sample)==105,'scope')
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'pop.sqlite';extract(pop,'unified_pubmed_qc_overlay_546.sqlite',p,POP_DB)
        with ro(p) as src:
            for r in rows:
                pmid=r['pmid'];raw,h,disp=src.execute('SELECT raw_json,record_sha256,disposition FROM population_review WHERE pmid=?',(pmid,)).fetchone()
                check(sha(raw.encode())==h==r['source_sha256'] and disp=='STAGED_SOURCE_DATE_QC','source binding')
                rec=json.loads(raw)
                check(rec['pmid']==pmid and rec['doi']==r['doi'] and any(i['type']=='pmc' and i['value']==r['pmcid'] for i in rec['identifiers']),'identifier binding')
                check(pmid in target[r['pair']] and r['in_sample_queue']==(pmid in sample),'scope binding')
                check(r['review_status']=='ABSTRACT_REVIEWED' and r['method_evidence'],'review state')
                for e in r['method_evidence']:
                    check(e['needle'] in rec['abstract_sections'][e['section']]['text'],'abstract evidence')
        check(fsha(p)==POP_DB,'source unchanged')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    (out/'review.json').write_bytes(REGISTRY.read_bytes())
    report=dict(status='PRIORITY_ABSTRACT_REVIEW_BOUND',abstract_reviewed=len(rows),sample_queue_reviewed=sum(r['in_sample_queue'] for r in rows),sample_queue_total=len(sample),decisions=dict(collections.Counter(r['decision'] for r in rows)),fulltext_reviewed=0,final_scores=0,confirmed_novelty=0,production_promoted=False,review_sha256=fsha(REGISTRY),source_db_sha256=POP_DB,scope='Assistant abstract assessments; automated source binding only. No full-text, independent reviewer, or population precision/recall claims.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pop',required=True);p.add_argument('--audit',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.pop,a.audit,a.out)
