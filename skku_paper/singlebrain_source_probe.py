"""Bounded public Zenodo metadata and file-access probe; no bulk data download."""
import argparse,datetime,hashlib,json,pathlib,re,time,urllib.request,urllib.error
REGISTRY=pathlib.Path(__file__).with_name('singlebrain_source_registry.json')
MAX_META=8*1024*1024
MAX_PREFIX=65536
def digest(b):return hashlib.sha256(b).hexdigest()
def check(ok,msg):
    if not ok:raise ValueError(msg)
def request(url,limit,headers=None):
    req=urllib.request.Request(url,headers={'User-Agent':'SKKU-Paper-Research-Audit/1.0','Accept-Encoding':'identity',**(headers or {})})
    with urllib.request.urlopen(req,timeout=45) as r:
        check(r.geturl().startswith('https://zenodo.org/'),'unexpected redirect')
        return r.status,dict(r.headers),r.read(limit)
def run(out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    reg=json.loads(REGISTRY.read_text());results=[];errors=[];candidate=None
    for rid,kind in reg['records'].items():
        try:
            status,headers,raw=request('https://zenodo.org/api/records/'+rid,MAX_META+1)
            check(status==200 and len(raw)<=MAX_META,'metadata response')
            (out/(rid+'.json')).write_bytes(raw)
            doc=json.loads(raw);meta=doc['metadata'];check(str(doc['id'])==rid,'record identifier')
            files=[]
            for f in doc.get('files',[]):
                name=f['key'];size=f['size'];checksum=f.get('checksum');url=f['links']['self']
                check(isinstance(size,int) and size>=0 and isinstance(name,str) and url.startswith('https://zenodo.org/'),'file metadata')
                files.append(dict(name=name,size=size,checksum=checksum,url=url))
            check(files and len({f['name'] for f in files})==len(files),'file manifest')
            row=dict(record_id=rid,kind=kind,title=meta['title'],doi=meta.get('doi'),access_right=meta.get('access_right'),license=meta.get('license'),metadata_sha256=digest(raw),files=files)
            results.append(row)
            if rid=='14908182' and meta.get('access_right')=='open':
                candidates=[f for f in files if f['size']>0 and f['name'].endswith(('.tsv.gz','.txt.gz','.csv.gz','.tsv','.txt'))]
                if candidates:candidate=min(candidates,key=lambda x:x['size'])
        except Exception as e:errors.append(dict(record_id=rid,error=type(e).__name__,detail=str(e)[:300]))
        time.sleep(1)
    probe={'status':'NOT_ATTEMPTED'}
    if candidate:
        try:
            status,h,raw=request(candidate['url'],MAX_PREFIX,{'Range':'bytes=0-65535'})
            check(status in (200,206) and raw,'file response')
            (out/'cis_file_prefix.bin').write_bytes(raw)
            probe=dict(status='PREFIX_READ_VERIFIED',file=candidate['name'],http_status=status,bytes=len(raw),sha256=digest(raw),content_range=h.get('Content-Range'),full_file_verified=False)
        except Exception as e:
            probe=dict(status='HOLD_PREFIX_ERROR',error=type(e).__name__,detail=str(e)[:300])
    (out/'manifest.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
    report=dict(status='SINGLEBRAIN_SOURCE_PROBE_COMPLETE' if not errors and probe['status']=='PREFIX_READ_VERIFIED' else 'HOLD_SOURCE_PROBE',records_verified=len(results),files_listed=sum(len(r['files']) for r in results),errors=errors,probe=probe,full_files_verified=0,genome_build_verified=False,effect_allele_verified=False,production_promoted=False,registry_sha256=digest(REGISTRY.read_bytes()),checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat())
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report,sort_keys=True),flush=True)
    return report['status']=='SINGLEBRAIN_SOURCE_PROBE_COMPLETE'
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args();raise SystemExit(0 if run(a.out) else 1)
