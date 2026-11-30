"""Bind all 546 archived hold evaluations to a non-promoting copy of the 26,174-record catalog."""
import argparse,collections,json,hashlib,pathlib,shutil,sqlite3,tempfile,zipfile
from qc_overlay_94 import check,sha,fsha,counts
from qc_date_hold_batch import BASE_DB,BASE_ZIP,scope,replay
from qc_date_hold_chain import read_checkpoint
CHAIN_SHA='95f6131ea2fdb6c4a704d30ec08d06784c54b1c923bce64e0752498b1b5c5e3b'
CHECKPOINT_SHA='978f50d53b98856b1541f58693a3508f337b7bd76a87eebeb61a2eba18257ca1'
EXPECTED={'PUBLISHER_DATE_EVIDENCE':434,'HOLD_TITLE_MISMATCH':17,'NOT_FOUND':1}
def table_hash(db,name):
    quoted='"'+name.replace('"','""')+'"'
    h=hashlib.sha256()
    for row in db.execute('SELECT * FROM '+quoted+' ORDER BY rowid'):
        for v in row:
            b=v if isinstance(v,bytes) else json.dumps(v,ensure_ascii=False,sort_keys=True).encode()
            h.update(type(v).__name__.encode()+b':'+str(len(b)).encode()+b':'+b)
        h.update(b'\n')
    return h.hexdigest()
def run(base,chain,out):
    check(fsha(base)==BASE_ZIP and fsha(chain)==CHAIN_SHA,'pinned archives')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp:
        t=pathlib.Path(tmp);source=t/'source.sqlite';checkpoint=t/'checkpoint.zip'
        with zipfile.ZipFile(base) as z,zipfile.ZipFile(chain) as c:
            check(z.testzip() is None and c.testzip() is None,'outer CRC')
            report=json.loads(c.read('chain_report.json'));history=json.loads(c.read('history.json'))
            check(report['status']=='CHAIN_COMPLETE' and report['external_evaluated']==546 and report['remaining']==0 and report['completed_batches']==17 and report['applied']==0 and not report['production_promoted'],'chain result')
            check(len(history)==17 and history[0]['previous']==40 and history[-1]['total']==452 and all(x['errors']==0 and x['new']==x['total']-x['previous'] for x in history) and all(a['total']==b['previous'] for a,b in zip(history,history[1:])),'chain history')
            check(report['checkpoint_sha256']==history[-1]['sha256']==CHECKPOINT_SHA,'checkpoint binding')
            with z.open('unified_pubmed_qc_overlay_94.sqlite') as s,source.open('xb') as d:shutil.copyfileobj(s,d)
            with c.open('checkpoint.zip') as s,checkpoint.open('xb') as d:shutil.copyfileobj(s,d)
        check(fsha(source)==BASE_DB,'source DB hash')
        rep,entries=read_checkpoint(checkpoint,CHECKPOINT_SHA)
        check(rep['errors']==0 and rep['cumulative_completed']==452 and rep['decisions']==EXPECTED,'date totals')
        target=t/'target.sqlite';shutil.copyfile(source,target)
        with sqlite3.connect(target) as db,zipfile.ZipFile(checkpoint) as z:
            db.execute('PRAGMA foreign_keys=ON')
            tables=[r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
            before={name:table_hash(db,name) for name in tables};baseline=counts(db)
            check(baseline.get('STAGED_SOURCE_DATE_QC')==25628 and sum(baseline.values())==26174,'population')
            rows={r['pmid']:r for r in scope(db)};db.row_factory=None
            rawdir=t/'raw';rawdir.mkdir()
            verified=replay(z,rows,rawdir)
            check(verified==entries and {r['pmid'] for r in entries}==set(rows),'complete replay')
            old={r[0] for r in db.execute('SELECT pmid FROM external_hold_evidence UNION SELECT pmid FROM doi_retry_evidence')}
            held={r[0] for r in db.execute("SELECT pmid FROM population_review WHERE disposition!='STAGED_SOURCE_DATE_QC'")}
            check(len(old)==94 and not old&set(rows) and old|set(rows)==held and len(held)==546,'exact hold coverage')
            db.set_authorizer(lambda action,arg1,arg2,dbname,source: sqlite3.SQLITE_DENY if action in (sqlite3.SQLITE_INSERT,sqlite3.SQLITE_UPDATE,sqlite3.SQLITE_DELETE,sqlite3.SQLITE_DROP_TABLE) and arg1 in tables else sqlite3.SQLITE_OK)
            db.execute("""CREATE TABLE date_hold_evidence(pmid TEXT PRIMARY KEY REFERENCES pubmed_population_records(pmid), record_sha256 TEXT NOT NULL, doi TEXT NOT NULL, original_date_status TEXT NOT NULL, decision TEXT NOT NULL, response_sha256 TEXT NOT NULL, response_raw BLOB NOT NULL, evidence_json TEXT NOT NULL, applied INTEGER NOT NULL DEFAULT 0 CHECK(applied=0))""")
            for e in entries:
                check(e['pubmed_dates']==json.loads(rows[e['pmid']]['raw_json'])['publication_dates'],'original dates')
                db.execute('INSERT INTO date_hold_evidence VALUES(?,?,?,?,?,?,?,?,0)',(e['pmid'],e['record_sha256'],e['doi'],e['date_status'],e['status'],e['raw_sha256'],z.read(e['raw_file']),json.dumps(e,ensure_ascii=False,sort_keys=True)))
            db.execute("""CREATE VIEW population_qc_audit_546 AS SELECT r.pmid,r.doi,r.title,r.source_status,r.date_status,r.disposition AS original_disposition, CASE WHEN e.pmid IS NOT NULL THEN 'AFFILIATION_CROSSREF' WHEN d.pmid IS NOT NULL THEN 'DOI_DUAL_SOURCE' WHEN t.pmid IS NOT NULL THEN 'DATE_CROSSREF' ELSE 'BASELINE_ONLY' END AS review_scope,coalesce(e.decision,d.decision,t.decision) AS external_decision, CASE WHEN r.disposition='STAGED_SOURCE_DATE_QC' THEN 'BASELINE_QC_PASS' WHEN e.decision IN ('ALIAS_LINK_CANDIDATE','AFFILIATION_RECOVERY_CANDIDATE') OR d.decision LIKE 'DOI_RECOVERY_CANDIDATE%' THEN 'RECOVERY_CANDIDATE_NOT_APPLIED' WHEN t.decision='PUBLISHER_DATE_EVIDENCE' THEN 'DATE_EVIDENCE_NOT_APPLIED' WHEN t.decision='HOLD_TITLE_MISMATCH' THEN 'TITLE_MISMATCH_HOLD' WHEN t.decision='NOT_FOUND' THEN 'SOURCE_NOT_FOUND_HOLD' WHEN e.pmid IS NOT NULL OR d.pmid IS NOT NULL THEN 'EXTERNAL_CHECKED_HOLD' ELSE 'NOT_CHECKED' END AS audit_status,0 AS applied FROM population_review r LEFT JOIN external_hold_evidence e USING(pmid) LEFT JOIN doi_retry_evidence d USING(pmid) LEFT JOIN date_hold_evidence t USING(pmid)""")
            totals=dict(db.execute('SELECT audit_status,count(*) FROM population_qc_audit_546 GROUP BY 1'))
            check(totals=={'BASELINE_QC_PASS':25628,'RECOVERY_CANDIDATE_NOT_APPLIED':7,'EXTERNAL_CHECKED_HOLD':87,'DATE_EVIDENCE_NOT_APPLIED':434,'TITLE_MISMATCH_HOLD':17,'SOURCE_NOT_FOUND_HOLD':1},'audit totals')
            check(db.execute('SELECT count(DISTINCT pmid) FROM population_qc_audit_546').fetchone()[0]==26174,'unique population')
            check(baseline==counts(db) and db.execute('SELECT count(*) FROM publications WHERE promotion!=0').fetchone()[0]==0,'no promotion')
            db.commit();db.set_authorizer(None)
            check(before=={name:table_hash(db,name) for name in tables},'original tables unchanged')
            check(db.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not db.execute('PRAGMA foreign_key_check').fetchall(),'integrity')
        check(fsha(source)==BASE_DB,'source unchanged')
        dest=out/'unified_pubmed_qc_overlay_546.sqlite';target.replace(dest)
    result=dict(status='OVERLAY_546_VERIFIED',population=26174,baseline_pass=25628,original_hold=546,external_evaluated=546,remaining=0,original_tables_preserved=len(tables),audit=totals,date_decisions=EXPECTED,applied=0,production_promoted=False,baseline_sha256=BASE_DB,checkpoint_sha256=CHECKPOINT_SHA,sqlite_sha256=fsha(dest))
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--chain',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.base,a.chain,a.out)
