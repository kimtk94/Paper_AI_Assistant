"""Screen 15 candidate genes in all 36 checksummed SingleBrain top association files."""
import argparse,collections,csv,gzip,hashlib,json,math,pathlib,re,tempfile,time,urllib.request,zipfile
from qc_overlay_94 import check,sha,fsha
ARCHIVE='1dd32af2d637a92fd796e0e00950d98756c927b02d2ccb51a21fe28f7221d70d'
PREFIX='7892572f4a9af897fb6433bc6cf2e7cfb3a0d544a382a0bc72804b40778f2326'
GENES='ABO ALDH2 CD40 F11 FGF5 FURIN GRK5 IL6RA KIAA0319 MMP12 PROCR SCARA5 SWAP70 TFPI TMPRSS5'.split()
GTF='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz'
def get(url,path,cap,expected=None,md5=None):
    req=urllib.request.Request(url,headers={'User-Agent':'SKKU-Paper-Research-Audit/1.0','Accept-Encoding':'identity'})
    h=hashlib.md5();s=hashlib.sha256();n=0
    with urllib.request.urlopen(req,timeout=90) as r,path.open('xb') as out:
        check(r.status==200 and r.geturl().startswith(('https://zenodo.org/','https://ftp.ebi.ac.uk/')),'download response')
        while True:
            b=r.read(1024*1024)
            if not b:break
            n+=len(b);check(n<=cap,'download cap');out.write(b);h.update(b);s.update(b)
    check(expected is None or n==expected,'size mismatch')
    check(md5 is None or h.hexdigest()==md5,'publisher MD5 mismatch')
    return dict(bytes=n,md5=h.hexdigest(),sha256=s.hexdigest())
def mapping(path):
    result=collections.defaultdict(set)
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            x=line.rstrip('\n').split('\t')
            if len(x)!=9 or x[2]!='gene':continue
            a=dict(re.findall(r'(\w+) "([^"]+)"',x[8]))
            if a.get('gene_name') in GENES:result[a['gene_name']].add(a['gene_id'])
    check(set(result)==set(GENES) and all(len(v)==1 for v in result.values()),'ambiguous or missing GENCODE gene')
    return {g:next(iter(v)) for g,v in result.items()}
def run(archive,out):
    check(fsha(archive)==ARCHIVE,'pinned archive')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None and sha(z.read('cis_file_prefix.bin'))==PREFIX,'archive evidence')
        raw=z.read('14908182.json');doc=json.loads(raw);manifest=json.loads(z.read('manifest.json'));rep=json.loads(z.read('report.json'))
        entry=next(x for x in manifest if x['record_id']=='14908182')
        check(entry['metadata_sha256']==sha(raw) and rep['status']=='SINGLEBRAIN_SOURCE_PROBE_COMPLETE' and str(doc['id'])=='14908182','record binding')
        desc=doc['metadata']['description']
        check(all(x in desc for x in ['983 European ancestry donors from 757 unique donors','GENCODE v38','position (hg38)','the effect allele that the beta is relative to','lowest adjusted P-value (qval)']),'dictionary')
        files=[f for f in entry['files'] if f['name'].endswith('_eqtl_top_assoc.tsv.gz')]
    check(len(files)==36 and len({f['name'] for f in files})==36 and sum(f['size'] for f in files)==59942299,'file scope')
    check(all(f['checksum'].startswith('md5:') and f['url'].startswith('https://zenodo.org/api/records/14908182/files/') for f in files),'manifest integrity')
    provenance=[];rows=[];errors=[]
    with tempfile.TemporaryDirectory() as tmp:
        tmp=pathlib.Path(tmp);gtf=tmp/'gencode.gtf.gz'
        gtf_meta=get(GTF,gtf,100*1024*1024);genes=mapping(gtf);inverse={v:g for g,v in genes.items()}
        check(len(inverse)==15,'gene uniqueness')
        for f in sorted(files,key=lambda x:x['name']):
            name=f['name'];cell=name.split('_eqtl_')[0];p=tmp/name
            try:
                meta=get(f['url'],p,f['size'],f['size'],f['checksum'][4:]);count=0;found=set();local=[]
                with gzip.open(p,'rt',newline='') as stream:
                    reader=csv.DictReader(stream,delimiter='\t')
                    check(set(['feature','variant_id','chr','pos','ref','alt','Allele','fixed_beta','fixed_sd','fixed_z','Fixed_P','Random_Z','Random_P','qval'])<=set(reader.fieldnames or []),'schema')
                    for r in reader:
                        count+=1
                        g=inverse.get(r['feature'])
                        if not g:continue
                        check(g not in found,'duplicate top gene');found.add(g)
                        check(r['Allele'] in (r['ref'],r['alt']) and int(r['pos'])>0,'allele/coordinate')
                        beta=float(r['fixed_beta']);sd=float(r['fixed_sd']);pv=float(r['Fixed_P']);q=float(r['qval'])
                        check(all(math.isfinite(x) for x in [beta,sd,pv,q]) and sd>0 and 0<=pv<=1 and 0<=q<=1,'numeric QC')
                        local.append(dict(gene=g,cell=cell,feature=r['feature'],variant_id=r['variant_id'],chrom=r['chr'],pos=int(r['pos']),ref=r['ref'],alt=r['alt'],effect_allele=r['Allele'],fixed_beta=beta,fixed_sd=sd,fixed_p=pv,qval=q,random_p=r['Random_P'],random_z=r['Random_Z'],fixed_p_lt_5e8=pv<5e-8,qval_lt_005=q<.05,source=name,source_sha256=meta['sha256'],genome_build='GRCh38',ancestry='EUR',state='TOP_ASSOCIATION_FOUND'))
                check(count>0,'empty file')
                rows.extend(local)
                for g in sorted(set(GENES)-found):rows.append(dict(gene=g,cell=cell,feature=genes[g],source=name,source_sha256=meta['sha256'],state='NO_EXACT_VERSIONED_FEATURE_IN_TOP_FILE'))
                provenance.append(dict(file=name,cell=cell,rows=count,matched=len(found),**meta))
            except Exception as e:errors.append(dict(file=name,error=type(e).__name__,detail=str(e)[:300]))
            finally:p.unlink(missing_ok=True)
            time.sleep(.5)
    found=[r for r in rows if r['state']=='TOP_ASSOCIATION_FOUND']
    result=dict(status='SINGLEBRAIN_TOP_SCREEN_COMPLETE' if not errors and len(rows)==540 else 'HOLD_PARTIAL',files_verified=len(provenance),files_expected=36,genes_mapped=len(genes),gene_cell_pairs=len(rows),top_matches=len(found),significant_fixed_p=sum(r['fixed_p_lt_5e8'] for r in found),significant_qval=sum(r['qval_lt_005'] for r in found),unique_genes_found=len({r['gene'] for r in found}),unique_genes_fixed_p=len({r['gene'] for r in found if r['fixed_p_lt_5e8']}),gene_summary={g:dict(top_matches=sum(r['gene']==g for r in found),fixed_p_hits=sum(r['gene']==g and r['fixed_p_lt_5e8'] for r in found),qval_hits=sum(r['gene']==g and r['qval_lt_005'] for r in found)) for g in GENES},errors=errors,genome_build_documented='GRCh38',effect_allele_documented=True,donor_cohort_count=983,unique_donors=757,gtf=gtf_meta,full_association_downloads=0,mr_performed=False,coloc_performed=False,production_promoted=False)
    for name,value in [('gene_mapping.json',genes),('file_provenance.json',provenance),('gene_cell_results.json',rows)]:
        (out/name).write_text(json.dumps(value,indent=2,sort_keys=True)+'\n')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True),flush=True)
    return result['status']=='SINGLEBRAIN_TOP_SCREEN_COMPLETE'
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();raise SystemExit(0 if run(a.archive,a.out) else 1)
