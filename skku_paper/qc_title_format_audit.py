"""Non-promoting title-format audit of archived date QC responses."""
import argparse, collections, html, json, pathlib, re, shutil, sqlite3, tempfile, unicodedata, zipfile
from qc_date_hold_batch import BASE_DB, BASE_ZIP, scope
from qc_overlay_94 import check, fsha, sha
from audit_pubmed_readback import title_key, norm_doi
CHECKPOINT='58ae61754bb92af4556b4f6707f171b850c1421a95fe316c8cffe9cfd8933333'
# Only harmless presentational emphasis is removed. Preserve sub/sup, math and other markup.
EMPHASIS=re.compile(r'</?(?:i|em|b|strong)(?:\s*)>',re.I)
def normalized(text):
    x=unicodedata.normalize('NFC',html.unescape(text or ''))
    x=EMPHASIS.sub('',x)
    # Unknown markup must not be silently flattened.
    if '<' in x or '>' in x:return None
    x=' '.join(x.casefold().split())
    x=re.sub(r' +([,;:.!?])',r'\1',x)
    return x[:-1].rstrip() if x.endswith('.') else x
def equivalent(a,b):
    x,y=normalized(a),normalized(b)
    return bool(x and y and x==y)
def run(base,checkpoint,out):
    check(fsha(base)==BASE_ZIP and fsha(checkpoint)==CHECKPOINT,'archive hashes')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(base) as z,zipfile.ZipFile(checkpoint) as prior:
        check(z.testzip() is None and prior.testzip() is None,'CRC')
        p=pathlib.Path(tmp)/'base.sqlite'
        with z.open('unified_pubmed_qc_overlay_94.sqlite') as a,p.open('xb') as b:shutil.copyfileobj(a,b)
        check(fsha(p)==BASE_DB,'DB SHA')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:rows={r['pmid']:r for r in scope(db)}
        report=json.loads(prior.read('report.json'));payload=prior.read('evidence.jsonl')
        check(sha(payload)==report['evidence_sha256'] and report['applied']==0 and not report['production_promoted'],'checkpoint')
        entries=[json.loads(l) for l in payload.splitlines()]
        check(len(entries)==len({r['pmid'] for r in entries})==40,'scope')
        results=[]
        for e in entries:
            row=rows[e['pmid']]
            check(row['record_sha256']==e['record_sha256'] and row['doi']==e['doi'],'binding')
            raw=prior.read(e['raw_file']);check(sha(raw)==e['raw_sha256'],'response hash')
            if e['status']!='HOLD_TITLE_MISMATCH':continue
            m=json.loads(raw)['message'];check(norm_doi(m.get('DOI'))==row['doi'],'DOI match')
            titles=m.get('title',[])
            strict=any(title_key(row['title'])==title_key(t) for t in titles)
            fmt=any(equivalent(row['title'],t) for t in titles)
            check(not strict,'original title decision')
            results.append(dict(pmid=row['pmid'],doi=row['doi'],original_status=e['status'],format_equivalent=fmt,pubmed_title=row['title'],publisher_titles=titles,original_date_status=row['date_status'],original_disposition=row['disposition'],publisher_dates={k:m[k].get('date-parts',[]) for k in ('published','published-online','published-print','issued') if isinstance(m.get(k),dict)},record_sha256=row['record_sha256'],response_sha256=e['raw_sha256'],applied=False))
        check(len(results)==1 and results[0]['pmid']=='30931629' and results[0]['format_equivalent'],'known case')
        check(fsha(p)==BASE_DB,'DB unchanged')
    result=dict(status='TITLE_FORMAT_AUDIT_VERIFIED',checked=40,mismatch_count=len(results),format_equivalent=sum(r['format_equivalent'] for r in results),applied=0,production_promoted=False,results=results)
    (out/'report.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--checkpoint',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.base,a.checkpoint,a.out)
