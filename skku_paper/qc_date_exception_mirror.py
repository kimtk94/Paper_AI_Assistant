"""Review 18 archived date exceptions, query Europe PMC only for the 15 unresolved cases."""
import argparse, collections, datetime, html, json, pathlib, re, shutil, sqlite3, tempfile, unicodedata, urllib.parse, zipfile
from qc_overlay_94 import check, sha, fsha, counts
from audit_pubmed_readback import norm_doi, norm_pmid, title_key
from pubmed_external_qc import fetch
ZIP_SHA='8fdb2e93fa0f0ba438405c2fff196c11ac58cfcbffb29145ee2a4ad3d3fe58a4'
DB_SHA='776c09545eee13bc42e9956b5d4215cea066912398f9461406e4c76d8d647a0b'
FORMATTING={'30931629','31701686','31746563'}
UNRESOLVED={'31062483','31396995','31419791','31441193','31468130','31639234','31665942','31692115','31705772','31783442','31822247','31856691','31881333','32042571','31671044'}
def normalized(text):
    x=unicodedata.normalize('NFC',html.unescape(text or ''))
    x=re.sub(r'</?(?:i|em|b|strong)(?:\s*)>','',x,flags=re.I)
    if '<' in x or '>' in x:return None
    x=' '.join(x.casefold().split())
    x=re.sub(r' +([,;:.!?])',r'\1',x)
    return x[:-1].rstrip() if x.endswith('.') else x
def equivalent(a,b):
    x,y=normalized(a),normalized(b)
    return bool(x and y and x==y)
def relation(a,b):
    if equivalent(a,b):return 'FORMAT_EQUIVALENT'
    return 'UNRESOLVED'
def mirror(row,status,raw,publisher_titles):
    if status==404:return {'mirror_status':'NOT_FOUND'}
    check(status==200,'unexpected HTTP status')
    records=json.loads(raw)['resultList']['result']
    matches=[r for r in records if r.get('source')=='MED' and norm_pmid(r.get('pmid') or r.get('id'))==row['pmid']]
    if len(matches)!=1:return {'mirror_status':'NOT_FOUND_MED_PMID' if not matches else 'HOLD_MULTIPLE_MED_RECORDS'}
    r=matches[0];title=r.get('title') or ''
    doi=norm_doi(r.get('doi'))
    pubmed_match=relation(row['title'],title)
    publisher_match=any(equivalent(t,title) for t in publisher_titles)
    state='MIRROR_DOI_TITLE_AGREES_WITH_PUBMED' if doi==row['doi'] and pubmed_match=='FORMAT_EQUIVALENT' else 'MIRROR_IDENTIFIER_OR_TITLE_CONFLICT'
    return dict(mirror_status=state,mirror_doi=doi,mirror_title=title,mirror_pubmed_title_relation=pubmed_match,mirror_publisher_title_equivalent=publisher_match,mirror_dates={k:r[k] for k in ('firstPublicationDate','firstIndexDate','electronicPublicationDate','journalInfo') if k in r})
def run(archive,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(fsha(archive)==ZIP_SHA,'input ZIP SHA')
    results=[];errors=[]
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC')
        p=pathlib.Path(tmp)/'base.sqlite'
        with z.open('unified_pubmed_qc_overlay_546.sqlite') as a,p.open('xb') as b:shutil.copyfileobj(a,b)
        check(fsha(p)==DB_SHA,'input DB SHA')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
            db.row_factory=sqlite3.Row
            rows=[dict(r) for r in db.execute("""SELECT e.*,r.title,r.raw_json,r.disposition,r.date_status,r.record_sha256 AS original_hash FROM date_hold_evidence e JOIN population_review r USING(pmid) WHERE e.decision IN ('HOLD_TITLE_MISMATCH','NOT_FOUND') ORDER BY CAST(e.pmid AS INTEGER)""")]
            check(len(rows)==18 and {r['pmid'] for r in rows}==FORMATTING|UNRESOLVED,'exception scope')
            for row in rows:
                pmid=row['pmid'];e=json.loads(row['evidence_json']);raw=row['response_raw']
                check(sha(raw)==row['response_sha256']==e['raw_sha256'] and sha(row['raw_json'].encode())==row['record_sha256']==row['original_hash'] and row['applied']==0 and row['disposition']=='HOLD_DATE','source binding')
                titles=[]
                if row['decision']=='HOLD_TITLE_MISMATCH':
                    message=json.loads(raw)['message'];check(norm_doi(message.get('DOI'))==row['doi'],'publisher DOI')
                    titles=message.get('title',[])
                else:check(e['http_status']==404,'archived missing response')
                fmt=any(equivalent(row['title'],t) for t in titles)
                check(fmt==(pmid in FORMATTING),'archived formatting scope')
                entry=dict(pmid=pmid,doi=row['doi'],pubmed_title=row['title'],publisher_titles=titles,original_decision=row['decision'],original_date_status=row['date_status'],format_equivalent=fmt,record_sha256=row['record_sha256'],publisher_response_sha256=row['response_sha256'],applied=False)
                if fmt:
                    entry['mirror_status']='NOT_REQUESTED_FORMAT_EQUIVALENT'
                else:
                    url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':'EXT_ID:'+pmid+' AND SRC:MED','format':'json','resultType':'core','pageSize':10})
                    try:
                        status,raw=fetch(url);name=pmid+'_europepmc.json'
                        (out/name).write_bytes(raw)
                        entry.update(mirror(row,status,raw,titles),mirror_response_sha256=sha(raw),mirror_raw_file=name,mirror_http_status=status,mirror_url=url,checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat())
                    except Exception as exc:
                        errors.append(dict(pmid=pmid,error=type(exc).__name__))
                        entry['mirror_status']='SOURCE_ERROR'
                results.append(entry)
        check(fsha(p)==DB_SHA,'source unchanged')
    check(len(results)==18 and sum(r['format_equivalent'] for r in results)==3,'audit scope')
    payload=''.join(json.dumps(r,ensure_ascii=False,sort_keys=True)+'\n' for r in results).encode()
    (out/'evidence.jsonl').write_bytes(payload)
    (out/'errors.json').write_text(json.dumps(errors))
    report=dict(status='EXCEPTION_MIRROR_REVIEW_COMPLETE' if not errors else 'HOLD_SOURCE_ERRORS',archive_sha256=ZIP_SHA,source_db_sha256=DB_SHA,archived_exceptions=18,format_equivalent=3,mirror_requested=15,mirror_completed=15-len(errors),errors=len(errors),mirror_decisions=dict(collections.Counter(r['mirror_status'] for r in results)),evidence_sha256=sha(payload),applied=0,production_promoted=False,scope_note='Europe PMC MED mirrors PubMed; agreement is not independent publisher validation. No dates or original decisions changed.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report),flush=True)
    return not errors
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();raise SystemExit(0 if run(a.archive,a.out) else 1)
