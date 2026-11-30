"""Replay pinned QC artifacts, preserving all original tables and holds."""
import argparse, collections, hashlib, json, pathlib, shutil, sqlite3, zipfile
SHA63='ae7ed9414550bfbdc0f660a9a2815d8857e81db20043cb407fe14289ec5cfeac'
SHA31='0de7db6237a3f182a86afd5aa25fa35f213fb6551879c3d63b66e46234ffaba3'
BASE_SHA='b3f3c7ec4e16efa6da74d670300962d2899178f3c0da38ab0be13d4354dc0948'
def check(ok, msg):
    if not ok: raise ValueError(msg)
def sha(data): return hashlib.sha256(data).hexdigest()
def fsha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def counts(db):
    return dict(db.execute('SELECT disposition,count(*) FROM population_review GROUP BY 1'))
def main(a,b,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(fsha(a)==SHA63 and fsha(b)==SHA31,'archive digest')
    target=out/'unified_pubmed_qc_overlay_94.sqlite'
    with zipfile.ZipFile(a) as z:
        check(z.testzip() is None,'base CRC')
        check(json.loads(z.read('report.json'))['sqlite_sha256']==BASE_SHA,'base manifest')
        with z.open('unified_pubmed_qc_overlay.sqlite') as s,target.open('xb') as d: shutil.copyfileobj(s,d)
    check(fsha(target)==BASE_SHA,'base sqlite hash')
    with sqlite3.connect(target) as db, zipfile.ZipFile(b) as z:
        db.row_factory=sqlite3.Row;db.execute('PRAGMA foreign_keys=ON')
        check(z.testzip() is None,'retry CRC')
        report=json.loads(z.read('report.json'))
        check(report['status']=='DOI_RETRY_EXECUTED' and report['resolved']==0 and not report['production_promoted'] and not report['source_db_modified'],'retry state')
        old={r['pmid'] for r in db.execute('SELECT pmid FROM external_hold_evidence')}
        for r in db.execute('SELECT e.*,p.record_sha256 AS baseline_hash,p.raw_json FROM external_hold_evidence e JOIN population_review p USING(pmid)'):
            check(sha(r['response_raw'])==r['response_sha256'] and sha(r['raw_json'].encode())==r['record_sha256']==r['baseline_hash'] and r['applied']==0,'prior record/response')
        rows=[json.loads(x) for x in z.read('evidence.jsonl').splitlines()];new={e['pmid'] for e in rows}
        expected={r[0] for r in db.execute("SELECT pmid FROM population_review WHERE source_status='HOLD_DOI_MISSING_OR_CONFLICT'")}
        check(len(old)==63 and len(rows)==len(new)==31 and new==expected and not old&new,'cohort coverage')
        before=counts(db);check(before.get('STAGED_SOURCE_DATE_QC')==25628 and sum(before.values())==26174,'baseline counts')
        original={r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        db.set_authorizer(lambda action,arg1,arg2,dbname,source: sqlite3.SQLITE_DENY if action in (sqlite3.SQLITE_INSERT,sqlite3.SQLITE_UPDATE,sqlite3.SQLITE_DELETE,sqlite3.SQLITE_DROP_TABLE) and arg1 in original and arg1!='sqlite_master' else sqlite3.SQLITE_OK)
        db.execute('CREATE TABLE doi_retry_evidence(pmid TEXT PRIMARY KEY REFERENCES pubmed_population_records(pmid), record_sha256 TEXT NOT NULL, decision TEXT NOT NULL, date_status TEXT NOT NULL, evidence_json TEXT NOT NULL, applied INTEGER NOT NULL DEFAULT 0 CHECK(applied=0))')
        db.execute('CREATE TABLE doi_retry_responses(pmid TEXT REFERENCES doi_retry_evidence(pmid), source TEXT NOT NULL, response_sha256 TEXT NOT NULL, raw BLOB NOT NULL, PRIMARY KEY(pmid,source))')
        for e in rows:
            r=db.execute('SELECT record_sha256,raw_json,date_status,disposition FROM population_review WHERE pmid=?',(e['pmid'],)).fetchone()
            check(r and r['record_sha256']==e['record_sha256']==sha(r['raw_json'].encode()) and r['date_status']==e['date_status'] and r['disposition']!='STAGED_SOURCE_DATE_QC','retry record binding')
            check(len(e['sources'])==2 and {s['source'] for s in e['sources']}=={'crossref','europepmc'},'response coverage')
            db.execute('INSERT INTO doi_retry_evidence VALUES(?,?,?,?,?,0)',(e['pmid'],e['record_sha256'],e['decision'],e['date_status'],json.dumps(e,sort_keys=True)))
            for s in e['sources']:
                raw=z.read(s['raw_file']);check(sha(raw)==s['raw_sha256'],'retry response hash')
                db.execute('INSERT INTO doi_retry_responses VALUES(?,?,?,?)',(e['pmid'],s['source'],s['raw_sha256'],raw))
        check(dict(collections.Counter(e['decision'] for e in rows))==report['decisions'],'decision totals')
        db.execute("""CREATE VIEW hold_review_overlay_94 AS SELECT r.pmid,r.disposition AS original_disposition, coalesce(e.decision,d.decision) AS decision,CASE WHEN e.decision IN ('ALIAS_LINK_CANDIDATE','AFFILIATION_RECOVERY_CANDIDATE') OR d.decision LIKE 'DOI_RECOVERY_CANDIDATE%' THEN 'RECOVERY_CANDIDATE_NOT_APPLIED' WHEN e.pmid IS NOT NULL OR d.pmid IS NOT NULL THEN 'EXTERNAL_CHECKED_HOLD' ELSE 'NOT_CHECKED' END AS overlay_status FROM population_review r LEFT JOIN external_hold_evidence e USING(pmid) LEFT JOIN doi_retry_evidence d USING(pmid) WHERE r.disposition!='STAGED_SOURCE_DATE_QC'""")
        totals=dict(db.execute('SELECT overlay_status,count(*) FROM hold_review_overlay_94 GROUP BY 1'))
        check(totals=={'EXTERNAL_CHECKED_HOLD':87,'NOT_CHECKED':452,'RECOVERY_CANDIDATE_NOT_APPLIED':7},'overlay totals')
        check(before==counts(db) and db.execute('SELECT count(*) FROM publications WHERE promotion!=0').fetchone()[0]==0,'baseline preserved')
        check(db.execute('SELECT count(*) FROM doi_retry_responses').fetchone()[0]==62,'responses stored')
        db.commit();db.set_authorizer(None)
        check(db.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not db.execute('PRAGMA foreign_key_check').fetchall(),'integrity/FK')
    result={'status':'OVERLAY_94_VERIFIED','baseline_pass':25628,'original_hold':546,'checked':94,'remaining':452,'candidate_not_applied':7,'applied':0,'production_promoted':False,'overlay':totals,'source_artifact_sha256':[SHA63,SHA31],'output_sqlite_sha256':fsha(target)}
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('retry');p.add_argument('out');a=p.parse_args();main(a.base,a.retry,a.out)
