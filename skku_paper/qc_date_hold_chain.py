"""Sequential bounded date QC; preserve last valid checkpoint on source or system failure."""
import argparse, json, pathlib, shutil, subprocess, sys, tempfile, zipfile
from qc_overlay_94 import check, sha, fsha
from qc_date_hold_batch import BASE_DB
PIN='58ae61754bb92af4556b4f6707f171b850c1421a95fe316c8cffe9cfd8933333'
def read_checkpoint(path,digest):
    check(fsha(path)==digest,'checkpoint digest')
    with zipfile.ZipFile(path) as z:
        check(z.testzip() is None,'checkpoint CRC')
        report=json.loads(z.read('report.json'));payload=z.read('evidence.jsonl')
        check(report['baseline_db_sha256']==BASE_DB and report['applied']==0 and report['production_promoted'] is False,'checkpoint policy')
        check(sha(payload)==report['evidence_sha256'],'checkpoint evidence digest')
        rows=[json.loads(line) for line in payload.splitlines()]
        check(len(rows)==len({r['pmid'] for r in rows})==len({r['doi'] for r in rows})==report['cumulative_completed'],'checkpoint unique scope')
        for r in rows:
            check(r['raw_file']==r['pmid']+'_crossref.json' and sha(z.read(r['raw_file']))==r['raw_sha256'],'raw hash')
            check(r['applied'] is False,'applied flag')
    return report,rows
def pack(folder,target):
    with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.iterdir()):
            check(p.is_file(),'unexpected directory');z.write(p,p.name)
def chain(base,prior,digest,out,max_batches):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(1<=max_batches<=17,'batch limit')
    report,rows=read_checkpoint(prior,digest);initial=len(rows)
    latest=out/'checkpoint.zip';shutil.copyfile(prior,latest)
    history=[];status='HOLD'
    try:
        for i in range(max_batches):
            if len(rows)==452:break
            with tempfile.TemporaryDirectory() as tmp:
                stage=pathlib.Path(tmp)/'stage';packed=pathlib.Path(tmp)/'stage.zip'
                cap=min(25,452-len(rows))
                proc=subprocess.run([sys.executable,str(pathlib.Path(__file__).with_name('qc_date_hold_batch.py')),'--base',str(base),'--prior',str(latest),'--prior-sha256',fsha(latest),'--out',str(stage),'--batch-size',str(cap)],check=False)
                check((stage/'report.json').is_file(),'stage failed before report')
                pack(stage,packed);new_report,new=read_checkpoint(packed,fsha(packed))
                check(new[:len(rows)]==rows,'prior evidence prefix changed')
                with zipfile.ZipFile(latest) as a,zipfile.ZipFile(packed) as b:
                    check(all(a.read(r['raw_file'])==b.read(r['raw_file']) for r in rows),'prior raw bytes changed')
                check(new_report['previous_completed']==len(rows) and new_report['requested']==cap and len(new)-len(rows)==new_report['new_completed'],'stage counts')
                check(len(new)-len(rows)+new_report['errors']==cap,'requested accounting')
                check(proc.returncode in (0,1) and ((proc.returncode==0)==(new_report['errors']==0)),'stage return mismatch')
                candidate=out/'checkpoint.next.zip';shutil.copyfile(packed,candidate);candidate.replace(latest)
                history.append(dict(batch=i+1,previous=len(rows),new=len(new)-len(rows),total=len(new),errors=new_report['errors'],sha256=fsha(latest)))
                rows=new;report=new_report
                (out/'history.json').write_text(json.dumps(history,indent=2))
                if report['errors']:break
        status='CHAIN_COMPLETE' if len(rows)==452 and report['errors']==0 else ('CHAIN_PARTIAL_SOURCE_ERRORS' if report['errors'] else 'CHAIN_BOUNDED_PARTIAL')
    except Exception as exc:
        status='CHAIN_SYSTEM_HOLD';(out/'error.txt').write_text(type(exc).__name__+': '+str(exc)[:500])
    result=dict(status=status,initial=initial,new=len(rows)-initial,cumulative=len(rows),remaining=452-len(rows),external_evaluated=94+len(rows),completed_batches=len(history),decisions=report['decisions'],checkpoint_sha256=fsha(latest),production_promoted=False,applied=0)
    (out/'chain_report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result),flush=True)
    return status in ('CHAIN_COMPLETE','CHAIN_BOUNDED_PARTIAL')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--prior',required=True);p.add_argument('--prior-sha256',default=PIN);p.add_argument('--out',required=True);p.add_argument('--max-batches',type=int,default=17)
    a=p.parse_args();raise SystemExit(0 if chain(a.base,a.prior,a.prior_sha256,a.out,a.max_batches) else 1)
