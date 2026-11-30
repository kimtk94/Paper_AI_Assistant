"""Retry only the remaining archived Europe PMC source error; preserve original QC decisions."""
import argparse,collections,datetime,json,pathlib,shutil,sqlite3,tempfile,urllib.parse,zipfile
from qc_overlay_94 import check,sha,fsha
from qc_date_exception_mirror import ZIP_SHA,DB_SHA,FORMATTING,UNRESOLVED,mirror,equivalent,fetch
PRIOR='8b7f7d11ba94c60f453bdb9f0edf240dfeb886065beb2c0e83ca4cf9743edd58'
ALLOWED_FAILED={'31692115','31881333'}
def run(base,prior,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(fsha(base)==ZIP_SHA and fsha(prior)==PRIOR,'pinned ZIPs')
    errors=[];results=[]
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(base) as a,zipfile.ZipFile(prior) as b:
        check(a.testzip() is None and b.testzip() is None,'CRC')
        p=pathlib.Path(tmp)/'base.sqlite'
        with a.open('unified_pubmed_qc_overlay_546.sqlite') as s,p.open('xb') as d:shutil.copyfileobj(s,d)
        check(fsha(p)==DB_SHA,'DB hash')
        rep=json.loads(b.read('report.json'));payload=b.read('evidence.jsonl')
        check(rep['status']=='HOLD_SOURCE_ERRORS' and rep['mirror_completed']==14 and rep['errors']==1 and rep['source_db_sha256']==DB_SHA and rep['applied']==0 and not rep['production_promoted'] and sha(payload)==rep['evidence_sha256'],'prior state')
        FAILED={e['pmid'] for e in json.loads(b.read('errors.json'))}
        check(len(FAILED)==1 and FAILED<=ALLOWED_FAILED,'failed scope')
        entries=[json.loads(x) for x in payload.splitlines()]
        check(len(entries)==18 and {e['pmid'] for e in entries}==FORMATTING|UNRESOLVED and {e['pmid'] for e in entries if e['mirror_status']=='SOURCE_ERROR'}==FAILED,'entry scope')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
            db.row_factory=sqlite3.Row
            for e in entries:
                pmid=e['pmid']
                row=dict(db.execute('SELECT r.title,r.raw_json,r.disposition,r.date_status,d.* FROM population_review r JOIN date_hold_evidence d USING(pmid) WHERE r.pmid=?',(pmid,)).fetchone())
                check(row['record_sha256']==e['record_sha256']==sha(row['raw_json'].encode()) and row['doi']==e['doi'] and row['title']==e['pubmed_title'] and row['date_status']==e['original_date_status'] and row['decision']==e['original_decision'] and row['disposition']=='HOLD_DATE' and not row['applied'] and not e['applied'],'record binding')
                raw=row['response_raw'];check(sha(raw)==row['response_sha256']==e['publisher_response_sha256'],'publisher hash')
                titles=json.loads(raw)['message'].get('title',[]) if row['decision']=='HOLD_TITLE_MISMATCH' else []
                check(titles==e['publisher_titles'] and any(equivalent(row['title'],t) for t in titles)==e['format_equivalent'],'title binding')
                if pmid in FORMATTING:
                    check(e['mirror_status']=='NOT_REQUESTED_FORMAT_EQUIVALENT','format hold')
                elif pmid not in FAILED:
                    name=e['mirror_raw_file'];check(name==pmid+'_europepmc.json','file path')
                    raw=b.read(name);check(sha(raw)==e['mirror_response_sha256'],'prior raw hash')
                    replay=mirror(row,e['mirror_http_status'],raw,titles)
                    check(all(e.get(k)==v for k,v in replay.items()),'prior decision')
                    (out/name).write_bytes(raw)
                else:
                    url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':'EXT_ID:'+pmid+' AND SRC:MED','format':'json','resultType':'core','pageSize':10})
                    try:
                        status,raw=fetch(url);decision=mirror(row,status,raw,titles);name=pmid+'_europepmc.json'
                        (out/name).write_bytes(raw)
                        e.update(decision,mirror_response_sha256=sha(raw),mirror_raw_file=name,mirror_http_status=status,mirror_url=url,checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat())
                    except Exception as exc:errors.append({'pmid':pmid,'error':type(exc).__name__})
                results.append(e)
        check(fsha(p)==DB_SHA,'source DB unchanged')
    data=''.join(json.dumps(e,ensure_ascii=False,sort_keys=True)+'\n' for e in results).encode()
    (out/'evidence.jsonl').write_bytes(data);(out/'errors.json').write_text(json.dumps(errors))
    report=dict(status='EXCEPTION_RETRY_COMPLETE' if not errors else 'HOLD_SOURCE_ERRORS',prior_sha256=PRIOR,source_db_sha256=DB_SHA,prior_replayed=14,retry_requested=1,retry_completed=1-len(errors),mirror_completed=15-len(errors),errors=len(errors),decisions=dict(collections.Counter(e['mirror_status'] for e in results)),evidence_sha256=sha(data),applied=0,production_promoted=False,scope='Europe PMC MED mirror; no independent publisher validation or date policy change')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report),flush=True);return not errors
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--prior',required=True);p.add_argument('--out',required=True);a=p.parse_args();raise SystemExit(0 if run(a.base,a.prior,a.out) else 1)
