"""Recover the pinned response-cap failure without discarding committed XML."""
import argparse
import json
import sqlite3
import tempfile
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
import pubmed_expand_10000 as expand
from pubmed_efetch_pilot import BASE, fetch as normal_fetch
from pubmed_backfill import audit, summarize, dump
from pubmed_scaleout import checked_zip, file_sha, sha
from audit_pubmed_readback import require

FAILED_SHA="81ac63f14f321bb88c58159f04bbcca17d7c255c2028b4ba7a79fced99b8a7f6"
GOOD_SHA="68bf821347cb5e2d17cb9d467c3f4500eb9ea26346a54f45e171d3335fe9624a"
FAILED_DB_SHA="cad3362f67523b10ac6396494e7f31f713c0da5b3e4cb492d4e6a9cfabaf8ee5"
LARGE_CAP=50_000_000

def fetch_with_cap(ids):
    try:
        return normal_fetch(ids)
    except ValueError as exc:
        if str(exc)!="response cap":
            raise
    # One bounded retry of the same IDs, preserving the exact returned raw XML.
    time.sleep(1)
    data=urllib.parse.urlencode(dict(db="pubmed",id=",".join(ids),retmode="xml",tool="skku_paper_audit")).encode()
    req=urllib.request.Request(BASE,data=data,headers={"User-Agent":"SKKU-Paper-Audit/1.0"})
    with urllib.request.urlopen(req,timeout=90) as r:
        raw=r.read(LARGE_CAP+1)
    require(len(raw)<=LARGE_CAP,"expanded response cap")
    return raw

def recover(a, target):
    rows,excluded,old_dois,_=expand.inputs(a.membership,a.staging559,a.baseline,a.catalog)
    plan=expand.make_plan(rows,excluded)
    with checked_zip(a.good,GOOD_SHA) as good, checked_zip(a.failed,FAILED_SHA) as failed, tempfile.TemporaryDirectory() as t:
        gr=json.loads(good.read("report.json")); fr=json.loads(failed.read("report.json"))
        require(gr["status"]=="CHECKPOINT_PARTIAL" and gr["committed"]==2000 and gr["production_promoted"] is False,"good scope")
        require(fr["status"]=="HOLD" and fr["error"]=="ValueError: response cap" and fr["production_promoted"] is False,"failed scope")
        require(set(failed.namelist())=={"report.json","checkpoint.sqlite"},"failed layout")
        gp=Path(t)/"good.sqlite"; fp=Path(t)/"failed.sqlite"
        gp.write_bytes(good.read("checkpoint.sqlite")); fp.write_bytes(failed.read("checkpoint.sqlite"))
        require(file_sha(gp)==gr["checkpoint_sha256"] and file_sha(fp)==fr["checkpoint_sha256"]==FAILED_DB_SHA,"checkpoint digest")
        with sqlite3.connect(gp.as_uri()+"?mode=ro",uri=True) as g, sqlite3.connect(fp.as_uri()+"?mode=ro",uri=True) as f:
            require(audit(g,plan,rows)==2000 and audit(f,plan,rows)==2400,"raw replay count")
            for table in ("metadata","plan"):
                require(g.execute("SELECT * FROM "+table+" ORDER BY 1").fetchall()==f.execute("SELECT * FROM "+table+" ORDER BY 1").fetchall(),"scope drift")
            for table, order in (("batches","batch_no"),("records","batch_no,pmid")):
                require(g.execute("SELECT * FROM "+table+" ORDER BY "+order).fetchall()==f.execute("SELECT * FROM "+table+" WHERE batch_no<80 ORDER BY "+order).fetchall(),"committed prefix changed")
            require(f.execute("SELECT batch_no,detail FROM errors").fetchall()==[(96,"ValueError")],"unexpected failure ledger")
            prior="".join(dump(r)+"\n" for r in summarize(g,old_dois)).encode()
            require(prior==good.read("publications.jsonl") and sha(prior)==gr["jsonl_sha256"],"good replay mismatch")
            rebuilt="".join(dump(r)+"\n" for r in summarize(f,old_dois)).encode()
        report={"status":"CHECKPOINT_PARTIAL","scope":gr["scope"],"production_promoted":False,"committed":2400,"checkpoint_sha256":file_sha(fp),"jsonl_sha256":sha(rebuilt),"recovered_from_failed_archive":FAILED_SHA}
        with zipfile.ZipFile(target,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.write(fp,"checkpoint.sqlite");z.writestr("publications.jsonl",rebuilt);z.writestr("report.json",json.dumps(report))
    return file_sha(target)

def main():
    p=argparse.ArgumentParser()
    for n in ("membership","staging559","baseline","catalog","good","failed","out"):p.add_argument("--"+n,required=True)
    a=p.parse_args();a.max_batches=24
    with tempfile.TemporaryDirectory() as t:
        target=Path(t)/"recovered.zip"
        a.resume_sha=recover(a,target);a.resume=str(target)
        expand.fetch=fetch_with_cap
        return expand.run(a)

if __name__=="__main__":
    raise SystemExit(0 if main() else 1)
