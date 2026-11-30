"""Post-readout ABO/FURIN reference LD and literature evidence; no causal promotion."""
import argparse,hashlib,json,math,pathlib,time,urllib.parse,urllib.request,urllib.error,zipfile
ARCHIVE='c2bd7d090f31a16dad9a504efa7e99c10791f75779d2692d794f144ddaf14740'
TARGETS={('ABO','Ext8','rs557317'),('ABO','Ext4','rs673578'),('FURIN','Ext','rs8039305')}
POPS=['CEU','GBR','CHB','JPT','CHS','KHV','CDX']
PAIR=('rs557317','rs673578')
CONTROL=('rs6792369','rs1042779','KHV')
BASE='https://rest.ensembl.org'
def check(v,m):
    if not v:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def get(path):
    url=BASE+path
    req=urllib.request.Request(url,headers={'Accept':'application/json','Content-Type':'application/json','User-Agent':'SKKU-Paper-reference-LD/1.0'})
    with urllib.request.urlopen(req,timeout=40) as r:
        check(r.status==200 and urllib.parse.urlsplit(r.geturl()).hostname=='rest.ensembl.org','HTTP source')
        raw=r.read(2000001)
    check(0<len(raw)<=2000000,'response bound')
    return url,raw,json.loads(raw)
def save_query(out,name,path):
    url,raw,obj=get(path);(out/(name+'.json')).write_bytes(raw)
    return obj,dict(url=url,sha256=sha(raw),bytes=len(raw))
def reference(out,v):
    obj,meta=save_query(out,v['rsid'],'/variation/human/'+v['rsid'])
    check(obj['name']==v['rsid'],'rsID identity')
    expected=dict(assembly_name='GRCh38',seq_region_name=str(v['chr']),start=v['pos'],end=v['pos'],strand=1,allele_string=v['ref']+'/'+v['alt'])
    observed=[{k:m.get(k) for k in expected} for m in obj['mappings'] if m.get('assembly_name')=='GRCh38']
    for m in observed:m['seq_region_name']=str(m['seq_region_name'])
    matches=[m for m in observed if m==expected]
    if len(matches)!=1:
        return dict(status='HOLD_REFERENCE_MISMATCH',expected=expected,observed=observed,field_mismatches=[[k for k in expected if m[k]!=expected[k]] for m in observed],exact_matches=len(matches),**meta)
    return dict(status='REFERENCE_MATCH',mapping=matches[0],**meta)
def pair(out,a,b,pop):
    name='1000GENOMES:phase_3:'+pop
    q=urllib.parse.urlencode({'population_name':name,'r2':0,'d_prime':0})
    obj,meta=save_query(out,'ld_'+a+'_'+b+'_'+pop,'/ld/human/pairwise/'+a+'/'+b+'?'+q)
    check(isinstance(obj,list),'LD response schema')
    if not obj:return dict(status='HOLD_EMPTY_RESPONSE',population=name,**meta)
    rows=[r for r in obj if {r.get('variation1'),r.get('variation2')}=={a,b} and r.get('population_name')==name]
    check(len(rows)==len(obj)==1,'LD identity or duplicate')
    r2,dp=float(rows[0]['r2']),float(rows[0]['d_prime'])
    check(math.isfinite(r2) and math.isfinite(dp) and 0<=r2<=1 and 0<=abs(dp)<=1,'LD numeric')
    return dict(status='REFERENCE_LD_REPORTED',population=name,r2=r2,d_prime=dp,**meta)
def run(archive,out):
    check(sha(archive.read_bytes())==ARCHIVE,'pinned archive')
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC')
        rep=json.loads(z.read('report.json'));rows=json.loads(z.read('ratios.json'))
    check(rep['status']=='EXPLORATORY_WALD_SCREEN_COMPLETE' and len(rows)==108 and not rep['production_promoted'],'source scope')
    hits=[r for r in rows if r['status']=='EXPLORATORY_RATIO' and r['p_bonferroni_108_delta_zero_covariance']<.05]
    check(len(hits)==3 and all(r['study']=='EUR_AIS' for r in hits) and {(r['gene'],r['cell'],r['variant']['rsid']) for r in hits}==TARGETS,'frozen followup targets')
    out.mkdir(parents=True,exist_ok=False);refs={};ld={};errors=[]
    def attempt(fn):
        try:return fn()
        except Exception as e:return dict(status='HOLD_ERROR',error=type(e).__name__,detail=str(e)[:240])
        finally:time.sleep(2)
    control=attempt(lambda:pair(out,*CONTROL))
    for r in hits:
        v=r['variant'];refs[v['rsid']]=attempt(lambda:reference(out,v))
    for pop in POPS:
        ld[pop]=attempt(lambda:pair(out,*PAIR,pop)) if control['status']=='REFERENCE_LD_REPORTED' and all(refs[x]['status']=='REFERENCE_MATCH' for x in PAIR) else dict(status='HOLD_REFERENCE_OR_CONTROL')
    n=sum(r['status']=='REFERENCE_LD_REPORTED' for r in ld.values())
    literature=[
      dict(pmid='40304040',url='https://pubmed.ncbi.nlm.nih.gov/40304040/',scope='2025 EUR/EAS plasma protein MR; ABO and FURIN already reported positive',review='ABSTRACT_REVIEWED'),
      dict(pmid='40596960',url='https://pubmed.ncbi.nlm.nih.gov/40596960/',scope='2025 UKB-PPP/deCODE MR and colocalization; FURIN nominated for stroke and AIS',review='ABSTRACT_REVIEWED'),
      dict(pmid='42911303',url='https://pubmed.ncbi.nlm.nih.gov/42911303/',scope='INTERVAL/deCODE pQTL MR; ABO-LAA suggestive colocalization',review='ABSTRACT_REVIEWED'),
      dict(pmid='31208196',url='https://pubmed.ncbi.nlm.nih.gov/31208196/',scope='2019 blood proteome MR; ABO reported for cardioembolic stroke',review='ABSTRACT_REVIEWED')]
    status='REFERENCE_LD_AUDIT_COMPLETE' if n==len(POPS) and all(r['status']=='REFERENCE_MATCH' for r in refs.values()) else 'HOLD_PARTIAL'
    result=dict(status=status,source_archive_sha256=ARCHIVE,targets=sorted([list(x) for x in TARGETS]),reference_matches=sum(r['status']=='REFERENCE_MATCH' for r in refs.values()),reference=refs,positive_control=control,populations_requested=len(POPS),populations_reported=n,ld=ld,literature=literature,novel_gene_claim=False,matched_gwas_ld_verified=False,independent_instrument_verified=False,phase_verified=False,coloc_performed=False,production_promoted=False,scope='Post-readout followup. Only ABO pair queried; FURIN has one selected lead, not proof of independence. 1000 Genomes reference LD not matched cohort LD. Empty/error never means r2=0. No pooling across cell types or pQTL/eQTL causal equivalence.')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n');print(json.dumps(result,sort_keys=True),flush=True)
    return status=='REFERENCE_LD_AUDIT_COMPLETE'
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();raise SystemExit(0 if run(a.archive,a.out) else 1)
