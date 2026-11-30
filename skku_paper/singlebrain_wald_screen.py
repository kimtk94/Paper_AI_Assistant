"""Exploratory single-variant ratios; no causal promotion or pooling."""
import argparse,collections,hashlib,json,math,pathlib,zipfile
OVERLAP_SHA='ae2974b8c365ae3f84d4c5c718814c5d597fc832ac117b019279064cdd94b6bb'
STRENGTH_SHA='e7dace7871a8816311f2f17356c76f4d195cedb8b099dabe30a53a1bbb38bb76'
STUDIES={'EUR_AIS':'GCST90104540','EAS_AIS':'GCST90104545'}
FAMILY=108
def require(x,msg):
    if not x:raise ValueError(msg)
def readzip(path,expected):
    require(hashlib.sha256(path.read_bytes()).hexdigest()==expected,'archive SHA256')
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None,'archive CRC')
        return {n:json.loads(z.read(n)) for n in z.namelist()}
def key(r):return tuple(r[k] for k in ('chr','pos','ref','alt','rsid'))
def ratio(x,y,sx,sy):
    require(all(math.isfinite(v) for v in (x,y,sx,sy)) and x!=0 and sx>0 and sy>0,'effect numeric')
    w=y/x;first=sy/abs(x);second=math.hypot(first,y*sx/(x*x))
    return {'ratio':w,'se_first_order':first,'se_delta_zero_covariance':second,'ci95_delta_zero_covariance':[w-1.959964*second,w+1.959964*second],'p_delta_zero_covariance':math.erfc(abs(w)/(second*math.sqrt(2)))}
def run(overlap,strength,out):
    a=readzip(overlap,OVERLAP_SHA);b=readzip(strength,STRENGTH_SHA)
    require(a['report.json']['status']=='INDEXED_AIS_AUDIT_COMPLETE' and b['report.json']['status']=='SINGLEBRAIN_STRENGTH_REPLAY_COMPLETE','source status')
    p=a['panel.json'];s=b['strength.json'];require(len(p)==38 and len(s)==54,'panel scope')
    ix={(key(r['variant']),r['gene'],r['cell']):r for r in s};require(len(ix)==54,'strength key uniqueness')
    outcomes={}
    for study,acc in STUDIES.items():
        d=a[study+'.json'];require(d['accession']==acc and d['source_status']=='INDEXED_SOURCE_READY' and len(d['rows'])==38,'GWAS source scope')
        outcomes[study]={key(r):r for r in d['rows']};require(set(outcomes[study])=={key(r) for r in p},'variant scope')
    rows=[];paired=[]
    for v in p:
        k=key(v)
        for l in v['links']:
            q=ix.pop((k,l['gene'],l['cell']));require(all(q[t]==l[t] for t in ('effect_allele','fixed_beta','fixed_sd','fixed_p','qval')) and q['eligibility']==v['state'] and q['passes_f10'],'QTL parity')
            ea=l['effect_allele'];require(ea in (v['ref'],v['alt']),'effect allele');sign=1 if ea==v['alt'] else -1
            per={}
            for study in STUDIES:
                g=outcomes[study][k];r=dict(gene=l['gene'],cell=l['cell'],variant={t:v[t] for t in ('chr','pos','ref','alt','rsid')},study=study,accession=STUDIES[study],effect_allele=ea,beta_x=l['fixed_beta'],se_x=l['fixed_sd'],f_proxy=q['f_proxy'],status=g['status'])
                if g['status']=='MATCHED_HARMONISED_ROW':
                    require(v['state']=='ELIGIBLE' and g['hm_code'] in (10,11,12,13) and 0<g['alt_eaf']<1 and 0<=g['p']<=1,'GWAS QC')
                    y=sign*g['beta_alt'];r.update(beta_y=y,se_y=g['se'],outcome_p=g['p'],outcome_eaf=g['alt_eaf'] if sign==1 else 1-g['alt_eaf'],orientation='ALT' if sign==1 else 'REF',**ratio(r['beta_x'],y,r['se_x'],g['se']))
                    r['p_bonferroni_108_delta_zero_covariance']=min(1,FAMILY*r['p_delta_zero_covariance']);r['status']='EXPLORATORY_RATIO'
                rows.append(r);per[study]=r
            if all(x['status']=='EXPLORATORY_RATIO' for x in per.values()):
                e,u=per['EAS_AIS'],per['EUR_AIS'];paired.append(dict(gene=l['gene'],cell=l['cell'],rsid=v['rsid'],eur_ratio=u['ratio'],eas_ratio=e['ratio'],direction='SAME' if e['ratio']*u['ratio']>0 else 'OPPOSITE' if e['ratio']*u['ratio']<0 else 'ZERO'))
    require(not ix and len(rows)==FAMILY and len(paired)==42,'fixed denominator')
    valid=[r for r in rows if r['status']=='EXPLORATORY_RATIO']
    require(collections.Counter(r['study'] for r in valid)=={'EUR_AIS':48,'EAS_AIS':42},'readback count')
    report=dict(status='EXPLORATORY_WALD_SCREEN_COMPLETE',family=FAMILY,computed=len(valid),held=FAMILY-len(valid),study_counts={s:dict(computed=sum(r['study']==s for r in valid),ref_flips=sum(r['study']==s and r['orientation']=='REF' for r in valid),nominal_delta_p=sum(r['study']==s and r['p_delta_zero_covariance']<.05 for r in valid),bonferroni_delta_p=sum(r['study']==s and r['p_bonferroni_108_delta_zero_covariance']<.05 for r in valid)) for s in STUDIES},common_links=len(paired),direction_counts=dict(collections.Counter(r['direction'] for r in paired)),genes=len({r['gene'] for r in valid}),ld_verified=False,exposure_unit_verified=False,sample_overlap_verified=False,coloc_performed=False,causal_mr_validated=False,production_promoted=False,scope='EUR top-selected QTL ratio to reported AIS beta, EAS transfer exploratory only. Delta SE assumes zero exposure-outcome covariance; no pooled estimates, ancestry interaction test, independent replication or causal claim. Bonferroni denominator 108 includes all missing links; descriptive only, not project-wide.')
    out.mkdir(parents=True,exist_ok=False)
    for name,obj in [('ratios.json',rows),('common_directions.json',paired),('report.json',report)]: (out/name).write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--overlap',type=pathlib.Path,required=True);p.add_argument('--strength',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();run(a.overlap,a.strength,a.out)
