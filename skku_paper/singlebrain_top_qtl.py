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
# NCBI Gene 3570 / HGNC:6019: IL6RA is an alias of IL6R.
# https://www.ncbi.nlm.nih.gov/gene/3570
ALIASES={'IL6RA':{'symbol':'IL6R','ensembl_stable':'ENSG00000160712','source':'https://www.ncbi.nlm.nih.gov/gene/3570'}}
PRIMARY={f'chr{i}' for i in range(1,23)}|{'chrX','chrY','chrM'}
def mapping(path):
    result={g:[] for g in GENES}
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            x=line.rstrip('\n').split('\t')
            if len(x)!=9 or x[2]!='gene':continue
            a=dict(re.findall(r'(\w+) "([^"]+)"',x[8]))
            symbol=a.get('gene_name')
            targets=[g for g in GENES if symbol==g or symbol==ALIASES.get(g,{}).get('symbol')]
            for target in targets:
                result[target].append(dict(gene_id=a['gene_id'],chrom=x[0],start=int(x[3]),end=int(x[4]),strand=x[6],gene_type=a.get('gene_type','UNKNOWN')))
    chosen={};diagnostics={}
    for g,candidates in result.items():
        eligible=[r for r in candidates if r['chrom'] in PRIMARY and r['gene_type']=='protein_coding']
        if g in ALIASES:
            eligible=[r for r in eligible if r['gene_id'].split('.')[0]==ALIASES[g]['ensembl_stable']]
        ids={r['gene_id'] for r in eligible}
        # Never choose arbitrarily between multiple primary protein-coding IDs.
        if len(ids)==1:chosen[g]=next(iter(ids))
        diagnostics[g]=dict(candidates=candidates,eligible=eligible,alias_evidence=ALIASES.get(g),chosen=chosen.get(g),status='MAPPED' if g in chosen else ('HOLD_AMBIGUOUS' if ids else 'HOLD_MISSING_PRIMARY_PROTEIN_CODING'))
    return chosen,diagnostics
def selftest():
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'fixture.gz'
        with gzip.open(p,'wt') as f:
            for chrom,g,ident,typ in [('chr9','ABO','ENSG1.1','protein_coding'),('chr9_ALT','ABO','ENSG2.1','protein_coding'),('chr12','ALDH2','ENSG3.1','protein_coding'),('chr12','ALDH2','ENSG4.1','protein_coding'),('chr1','F11','ENSG5.1','pseudogene'),('chr1','IL6R','ENSG00000160712.15','protein_coding'),('chr1','IL6R','ENSG999.1','protein_coding')]:
                f.write(f'{chrom}\ttest\tgene\t1\t2\t.\t+\t.\tgene_id "{ident}"; gene_name "{g}"; gene_type "{typ}";\n')
        chosen,diag=mapping(p)
        check(chosen=={'ABO':'ENSG1.1','IL6RA':'ENSG00000160712.15'} and diag['ALDH2']['status']=='HOLD_AMBIGUOUS' and diag['F11']['status']=='HOLD_MISSING_PRIMARY_PROTEIN_CODING','mapping regression')
def run(archive,out):
    selftest()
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
        gtf_meta=get(GTF,gtf,100*1024*1024);genes,diag=mapping(gtf);inverse={v:g for g,v in genes.items()}
        (out/'mapping_diagnostics.json').write_text(json.dumps(diag,indent=2,sort_keys=True)+'\n')
        (out/'gene_mapping.json').write_text(json.dumps(genes,indent=2,sort_keys=True)+'\n')
        print(json.dumps({'mapping_status':{g:r['status'] for g,r in diag.items()},'mapped':len(genes),'gtf':gtf_meta}),flush=True)
        check(len(inverse)==len(genes),'gene uniqueness')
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
                for g in sorted(set(GENES)-found):rows.append(dict(gene=g,cell=cell,feature=genes.get(g),source=name,source_sha256=meta['sha256'],state='NO_EXACT_VERSIONED_FEATURE_IN_TOP_FILE' if g in genes else 'HOLD_GENE_MAPPING'))
                provenance.append(dict(file=name,cell=cell,rows=count,matched=len(found),**meta))
            except Exception as e:errors.append(dict(file=name,error=type(e).__name__,detail=str(e)[:300]))
            finally:p.unlink(missing_ok=True)
            time.sleep(.5)
    found=[r for r in rows if r['state']=='TOP_ASSOCIATION_FOUND']
    result=dict(status='SINGLEBRAIN_TOP_SCREEN_COMPLETE' if not errors and len(rows)==540 and len(genes)==15 else 'HOLD_PARTIAL',files_verified=len(provenance),files_expected=36,genes_mapped=len(genes),unresolved_genes=sorted(set(GENES)-set(genes)),gene_cell_pairs=len(rows),top_matches=len(found),significant_fixed_p=sum(r['fixed_p_lt_5e8'] for r in found),significant_qval=sum(r['qval_lt_005'] for r in found),unique_genes_found=len({r['gene'] for r in found}),unique_genes_fixed_p=len({r['gene'] for r in found if r['fixed_p_lt_5e8']}),gene_summary={g:dict(top_matches=sum(r['gene']==g for r in found),fixed_p_hits=sum(r['gene']==g and r['fixed_p_lt_5e8'] for r in found),qval_hits=sum(r['gene']==g and r['qval_lt_005'] for r in found)) for g in GENES},errors=errors,genome_build_documented='GRCh38',effect_allele_documented=True,donor_cohort_count=983,unique_donors=757,gtf=gtf_meta,full_association_downloads=0,mr_performed=False,coloc_performed=False,production_promoted=False)
    for name,value in [('gene_mapping.json',genes),('file_provenance.json',provenance),('gene_cell_results.json',rows)]:
        (out/name).write_text(json.dumps(value,indent=2,sort_keys=True)+'\n')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True),flush=True)
    return result['status']=='SINGLEBRAIN_TOP_SCREEN_COMPLETE'
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();raise SystemExit(0 if run(a.archive,a.out) else 1)
