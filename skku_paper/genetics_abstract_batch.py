"""Validate eight genetics abstract reviews and cumulative stratified queue coverage."""
import argparse,collections,json,pathlib,tempfile,zipfile
from qc_overlay_94 import check,sha,fsha
from department_paper_links import extract,ro
from population_orcid_audit import ZIP_SHA as POP_ZIP,DB_SHA as POP_DB
from priority_abstract_review import AUDIT_ZIP,QUEUE_SHA
PRIOR_ZIP='95f0f551b0a16293bae1ccd0cf21d2476b9a1c06820f59a542c02ab846106137'
PRIOR_SHA='1ac49e2f112422a2471c0195d76f73eeed3cea58748adf8df91d65edc27b16d0'
REGISTRY=pathlib.Path(__file__).with_name('genetics_abstract_batch.json')
STRATA={'method:gwas','method:qtl','method:mendelian_randomization'}
def run(pop,audit,prior,out):
    check(fsha(pop)==POP_ZIP and fsha(audit)==AUDIT_ZIP and fsha(prior)==PRIOR_ZIP,'pinned inputs')
    with zipfile.ZipFile(audit) as z:
        payload=z.read('review_queue.jsonl');check(z.testzip() is None and sha(payload)==QUEUE_SHA,'queue integrity')
    queue={r['pmid']:r for r in map(json.loads,payload.splitlines())}
    with zipfile.ZipFile(prior) as z:
        payload=z.read('review.json');rep=json.loads(z.read('report.json'))
        check(z.testzip() is None and sha(payload)==PRIOR_SHA==rep['review_sha256'] and rep['status']=='PRIORITY_ABSTRACT_REVIEW_BOUND' and not rep['production_promoted'],'prior integrity')
    old=json.loads(payload);rows=json.loads(REGISTRY.read_text())
    expected={p for p,r in queue.items() if STRATA.intersection(r['strata'])}
    check(len(queue)==105 and len(rows)==len(expected)==8 and {r['pmid'] for r in rows}==expected and not expected.intersection(r['pmid'] for r in old),'scope')
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'pop.sqlite';extract(pop,'unified_pubmed_qc_overlay_546.sqlite',p,POP_DB)
        with ro(p) as src:
            for r in rows:
                pmid=r['pmid'];raw,h,disp=src.execute('SELECT raw_json,record_sha256,disposition FROM population_review WHERE pmid=?',(pmid,)).fetchone()
                check(sha(raw.encode())==h==r['source_sha256']==queue[pmid]['source_sha256'] and disp=='STAGED_SOURCE_DATE_QC','source binding')
                rec=json.loads(raw);check(rec['pmid']==pmid and rec['doi']==r['doi'] and r['strata']==queue[pmid]['strata'],'metadata binding')
                check(r['review_status']=='ABSTRACT_REVIEWED' and r['reviewer']=='ASSISTANT' and not r['fulltext_verified'] and not r['novelty_verified'] and r['dataset_access']=='NOT_VERIFIED','review state')
                for e in r['evidence']:check(e['needle'] in rec['abstract_sections'][e['section']]['text'],'abstract evidence')
        check(fsha(p)==POP_DB,'source unchanged')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    (out/'reviews.json').write_bytes(REGISTRY.read_bytes())
    union={r['pmid'] for r in old+rows};covered=union.intersection(queue)
    check(len(union)==12 and len(covered)==9,'cumulative coverage')
    report=dict(status='GENETICS_ABSTRACT_BATCH_BOUND',new_abstract_reviews=len(rows),cumulative_abstract_reviews=len(union),sample_queue_reviewed=len(covered),sample_queue_total=len(queue),remaining=len(queue)-len(covered),method_strata_covered=sorted(STRATA),preprint_doi_candidates=sum(r['doi'].startswith('10.1101/') for r in rows),fulltext_reviewed=0,verified_datasets=0,final_scores=0,confirmed_novelty=0,production_promoted=False,review_sha256=fsha(REGISTRY),source_db_sha256=POP_DB,scope='Assistant abstract interpretation and deterministic source binding; not independent semantic adjudication or classifier precision/recall.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pop',required=True);p.add_argument('--audit',required=True);p.add_argument('--prior',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.pop,a.audit,a.prior,a.out)
