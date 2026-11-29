"""Bounded public Zenodo feasibility audit, not MR/coloc or paper reproduction."""
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import urllib.request
import urllib.error
from pathlib import Path

BASE="https://zenodo.org"
RECORDS=(14908182,15860673,15860973,16051904,18332620,18320789)
CODE_FILES={
18332620:("RajLabMSSM/mmQTL-pipeline-publication_v2.0.zip","e6903552a2b02ae4c8c318b0dd4e0801"),
18320789:("RajLabMSSM/downstream-QTL-publication_v2.1.zip","129112f3f4dcd7d7fca6b619853d5a1f")}
MAX_FILE=20*1024*1024
def get(url,limit):
    req=urllib.request.Request(url,headers={"User-Agent":"SKKU-Paper-feasibility/1.0","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=30) as r:
        if not r.geturl().startswith(("https://zenodo.org/","https://www.zenodo.org/")):
            raise ValueError("Unexpected redirect host")
        data=r.read(limit+1)
    if len(data)>limit: raise ValueError("Byte cap exceeded")
    return data
def inventory(record_id,raw):
    d=json.loads(raw)
    if str(d.get("id"))!=str(record_id): raise ValueError("record identity mismatch")
    entries=[]
    for f in d.get("files",[]):
        k=f["key"]; size=f["size"]; checksum=f["checksum"]
        if not isinstance(size,int) or size<0 or not re.fullmatch(r"md5:[0-9a-f]{32}",checksum) or ("\\" in k) or ("/" in k and k != CODE_FILES.get(record_id, (None, None))[0]):
            raise ValueError("invalid file metadata")
        entries.append({"name":k,"bytes":size,"md5":checksum[4:]})
    if not entries or len({x["name"] for x in entries})!=len(entries): raise ValueError("empty or duplicate file inventory")
    return {"id":record_id,"doi":d.get("doi"),"title":d.get("metadata",{}).get("title"),"access":d.get("metadata",{}).get("access_right"),"files":entries}
def download(record_id,f):
    from urllib.parse import quote
    if f["bytes"]>MAX_FILE: raise ValueError("file above cap")
    data=get(f"{BASE}/api/records/{record_id}/files/{quote(f['name'],safe='/')}/content",MAX_FILE)
    if len(data)!=f["bytes"] or hashlib.md5(data).hexdigest()!=f["md5"]: raise ValueError("file size or MD5 mismatch")
    return data
def sample_header(data,name):
    stream=gzip.GzipFile(fileobj=io.BytesIO(data)) if name.endswith(".gz") else io.BytesIO(data)
    with stream:
        text=stream.read(128*1024).decode("utf-8",errors="strict")
    lines=text.splitlines()
    if len(lines)<2: raise ValueError("no sample rows")
    header=lines[0].split("\t")
    rows=[line.split("\t") for line in lines[1:6] if line]
    if len(header)<2 or not rows or any(len(r)!=len(header) for r in rows): raise ValueError("TSV schema mismatch")
    return {"header":header,"sample_rows_examined":len(rows),"genome_build":"NOT_VERIFIED","effect_allele_semantics":"NOT_VERIFIED","full_locus_available":False}
def run(out):
    out.mkdir(parents=True,exist_ok=False)
    report={"records":{},"code":{},"cis_sample":None,"mr_ready":False,"coloc_ready":False,"production_promoted":False}
    for rid in RECORDS:
        try:
            raw=get(f"{BASE}/api/records/{rid}",4*1024*1024)
            (out/f"record-{rid}.json").write_bytes(raw)
            meta=inventory(rid,raw)
            report["records"][str(rid)]={"status":"METADATA_VERIFIED",**meta}
            if rid in CODE_FILES:
                name,expected=CODE_FILES[rid]
                f=next(x for x in meta["files"] if x["name"]==name)
                if f["md5"]!=expected: raise ValueError("publisher checksum drift")
                blob=download(rid,f)
                import zipfile
                with zipfile.ZipFile(io.BytesIO(blob)) as z:
                    if not z.namelist(): raise ValueError("empty ZIP")
                    members=len(z.namelist())
                report["code"][str(rid)]={"status":"MD5_VERIFIED","bytes":len(blob),"md5":expected,"zip_members":members}
            if rid==14908182:
                candidates=[f for f in meta["files"] if f["bytes"]<=MAX_FILE and re.search(r"top|lead|signif",f["name"],re.I) and f["name"].endswith((".tsv.gz",".tsv"))]
                if candidates:
                    f=min(candidates,key=lambda x:(x["bytes"],x["name"]))
                    blob=download(rid,f)
                    report["cis_sample"]={"status":"MD5_AND_HEADER_VERIFIED","file":f,**sample_header(blob,f["name"])}
                else:
                    report["cis_sample"]={"status":"NO_BOUNDED_TOP_TSV"}
        except Exception as e:
            report["records"].setdefault(str(rid),{"status":"SOURCE_ACCESS_OR_VALIDATION_FAILED"})
            report["records"][str(rid)]["error"]=str(e)[:400]
    report["access_gate"]="BOUNDED_SAMPLE_VERIFIED" if report["cis_sample"] and report["cis_sample"]["status"]=="MD5_AND_HEADER_VERIFIED" else "HOLD"
    (out/"audit.json").write_text(json.dumps(report,indent=2,sort_keys=True),encoding="utf8")
    print(json.dumps({"record_status":{k:v["status"] for k,v in report["records"].items()},"errors":{k:v["error"] for k,v in report["records"].items() if "error" in v},"code":report["code"],"cis_sample":report["cis_sample"],"access_gate":report["access_gate"],"mr_ready":False,"coloc_ready":False},sort_keys=True))
    return report
if __name__=="__main__":
    r=run(Path(sys.argv[1]))
    sys.exit(0 if r["access_gate"]=="BOUNDED_SAMPLE_VERIFIED" and len(r["code"])==2 and all(v["status"]=="METADATA_VERIFIED" and "error" not in v for v in r["records"].values()) else 1)
