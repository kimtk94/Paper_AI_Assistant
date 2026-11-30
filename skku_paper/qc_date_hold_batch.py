"""Bounded, resumable publisher-date evidence for the 452 unreviewed date holds."""
import argparse,collections,datetime,hashlib,json,pathlib,shutil,sqlite3,tempfile,urllib.parse,zipfile
from pubmed_external_qc import fetch,crossref
from qc_overlay_94 import check,sha,fsha
BASE_ZIP='3dccbf1dadfee24909e34b33e8223e0cbce03b6f3a8948790529c2f9bb3de889'
BASE_DB='ac249fd1a4ad5eb9f30716b835608c14931b2e27b6343b65f6dc25c3db1b3e07'
EXPECTED={'HOLD_BOUNDARY_CONFLICT':437,'HOLD_DATE_BOUNDARY':9,'HOLD_DATE_UNPARSED_OR_MULTIPLE':6}
RANK={'HOLD_DATE_UNPARSED_OR_MULTIPLE':0,'HOLD_DATE_BOUNDARY':1,'HOLD_BOUNDARY_CONFLICT':2}
DATE_KEYS=('published-online','published-print','published','issued')
def jsonl(rows): return ''.join(json.dumps(e,sort_keys=True,ensure_ascii=False)+'\n' for e in rows).encode()
def date_parts(message):
    return {k:message[k].get('date-parts',[]) for k in DATE_KEYS if isinstance(message.get(k),dict)}
def verdict(row,status,raw):
    if status==404:return 'NOT_FOUND',{}
    check(status==200,'unexpected HTTP status')
    d=json.loads(raw);v,_=crossref(row,d)
    if v.startswith('HOLD'):return v,{}
    dates=date_parts(d['message'])
    return ('PUBLISHER_DATE_EVIDENCE' if any(dates.values()) else 'PUBLISHER_DATE_MISSING'),dates
def scope(db):
    db.row_factory=sqlite3.Row
    rows=[dict(r) for r in db.execute("""SELECT r.pmid,r.doi,r.title,r.date_status,r.source_status,r.disposition,r.record_sha256,r.raw_json FROM population_review r JOIN hold_review_overlay_94 h USING(pmid) WHERE h.overlay_status='NOT_CHECKED'""")]
    check(len(rows)==452 and len({r['pmid'] for r in rows})==len({r['doi'] for r in rows})==452,'unique scope')
    check(dict(collections.Counter(r['date_status'] for r in rows))==EXPECTED,'date reasons')
    check(all(r['source_status']=='STAGED_SOURCE_METADATA' and r['disposition']=='HOLD_DATE' and r['doi'] and sha(r['raw_json'].encode())==r['record_sha256'] for r in rows),'source binding')
    old={r[0] for r in db.execute("SELECT r.doi FROM population_review r JOIN hold_review_overlay_94 h USING(pmid) WHERE h.overlay_status!='NOT_CHECKED'")}
    check(not old & {r['doi'] for r in rows},'previous DOI overlap')
    return sorted(rows,key=lambda r:(RANK[r['date_status']],int(r['pmid'])))
def replay(z,rows,out):
    rep=json.loads(z.read('report.json'));check(rep['baseline_db_sha256']==BASE_DB and rep['production_promoted'] is False and rep['applied']==0,'prior state')
    payload=z.read('evidence.jsonl');check(sha(payload)==rep['evidence_sha256'],'prior evidence hash')
    entries=[json.loads(l) for l in payload.splitlines()];seen=set()
    for e in entries:
        pmid=e['pmid'];check(pmid in rows and pmid not in seen,'prior scope');seen.add(pmid)
        row=rows[pmid];check(e['record_sha256']==row['record_sha256'] and e['doi']==row['doi'] and e['date_status']==row['date_status'],'prior record')
        check(e['raw_file']==pmid+'_crossref.json','prior file path')
        raw=z.read(e['raw_file']);check(sha(raw)==e['raw_sha256'],'prior response hash')
        v,dates=verdict(row,e['http_status'],raw);check(v==e['status'] and dates==e['publisher_dates'],'prior decision replay')
        (out/e['raw_file']).write_bytes(raw)
    check(len(entries)==rep['cumulative_completed'],'prior count')
    return entries
def run(args):
    out=pathlib.Path(args.out);out.mkdir(parents=True,exist_ok=False)
    check(1<=args.batch_size<=25,'batch cap')
    check(fsha(args.base)==BASE_ZIP,'baseline ZIP SHA')
    check(bool(args.prior)==bool(args.prior_sha256),'prior and hash required together')
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(args.base) as z:
        check(z.testzip() is None,'baseline CRC')
        p=pathlib.Path(tmp)/'base.sqlite'
        with z.open('unified_pubmed_qc_overlay_94.sqlite') as s,p.open('xb') as d:shutil.copyfileobj(s,d)
        check(fsha(p)==BASE_DB,'baseline SQLite SHA')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:ordered=scope(db)
        rows={r['pmid']:r for r in ordered}
        completed=[]
        if args.prior:
            check(fsha(args.prior)==args.prior_sha256,'prior ZIP SHA')
            with zipfile.ZipFile(args.prior) as prior:
                check(prior.testzip() is None,'prior CRC');completed=replay(prior,rows,out)
        previous=len(completed);seen={e['pmid'] for e in completed}
        plan=[r for r in ordered if r['pmid'] not in seen][:args.batch_size]
        errors=[]
        for row in plan:
            pmid=row['pmid'];url='https://api.crossref.org/works/'+urllib.parse.quote(row['doi'],safe='/')
            try:
                status,raw=fetch(url);v,dates=verdict(row,status,raw)
                filename=pmid+'_crossref.json';(out/filename).write_bytes(raw)
                completed.append(dict(pmid=pmid,doi=row['doi'],record_sha256=row['record_sha256'],date_status=row['date_status'],status=v,publisher_dates=dates,pubmed_dates=json.loads(row['raw_json'])['publication_dates'],http_status=status,raw_file=filename,raw_sha256=sha(raw),checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=url,applied=False))
            except Exception as exc:
                errors.append(dict(pmid=pmid,error_type=type(exc).__name__,detail=str(exc)[:200]))
        check(fsha(p)==BASE_DB,'baseline unchanged')
        check(len(completed)==len({e['pmid'] for e in completed}),'duplicate results')
    payload=jsonl(completed);(out/'evidence.jsonl').write_bytes(payload)
    (out/'errors.jsonl').write_bytes(jsonl(errors))
    report=dict(status='DATE_EVIDENCE_BATCH_VERIFIED' if not errors else 'HOLD_SOURCE_ERRORS',baseline_db_sha256=BASE_DB,original_holds=546,baseline_checked=94,scope=EXPECTED,previous_completed=previous,requested=len(plan),new_completed=len(completed)-previous,cumulative_completed=len(completed),remaining=452-len(completed),errors=len(errors),decisions=dict(collections.Counter(e['status'] for e in completed)),evidence_sha256=sha(payload),applied=0,production_promoted=False,scope_note='Date evidence only; no original disposition or date policy change')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report));return not errors
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--out',required=True);p.add_argument('--batch-size',type=int,default=15);p.add_argument('--prior');p.add_argument('--prior-sha256');raise SystemExit(0 if run(p.parse_args()) else 1)
