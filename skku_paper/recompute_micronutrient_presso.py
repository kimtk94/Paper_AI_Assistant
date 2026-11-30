"""Exploratory MR-PRESSO Monte Carlo and corrected subset audit."""
import hashlib,json,math,re,sys,zipfile,itertools
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import t,norm
SHA='be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf'
N=10000; SEED=20261130
def check(ok,msg):
    if not ok: raise ValueError(msg)
def digest(b): return hashlib.sha256(b).hexdigest()
def key(r): return tuple(r[k] for k in ('exposure','outcome','cohort'))
def loo(x,y,w):
    xx=w*x*x;xy=w*x*y
    return (xy.sum(axis=-1,keepdims=True)-xy)/(xx.sum(axis=-1,keepdims=True)-xx)
def match(a,b): return abs(a-b)<=.000500001
def run(src,out):
    check(digest(src.read_bytes())==SHA,'archive hash')
    with zipfile.ZipFile(src) as z:
        check(z.testzip() is None,'CRC'); report=json.loads(z.read('report.json'))
        def load(n):
            b=z.read(n+'.jsonl');r=[json.loads(l) for l in b.splitlines()];check(digest(b)==report['files'][n]['sha256'] and len(r)==report['files'][n]['rows'],n);return r
        iv={(r['exposure'],r['rsid']):r['values'][4:6] for r in load('instruments')};g=defaultdict(list)
        for r in load('snp_outcome_associations'):
            if r['available']:g[key(r)].append((r['rsid'],*iv[r['exposure'],r['rsid']],*r['values'][:2]))
        published=load('mr_results')
    rng=np.random.default_rng(SEED);c=Counter();rows=[]
    for r in published:
        v=r['values'];a=g[key(r)];n=len(a);check(n==v[6],'NSNP')
        if v[26]=='NA':check(n<4,'eligibility');c['ineligible']+=1;continue
        check(n>=4,'eligibility');ids=[a0[0] for a0 in a];x,sx,y,sy=np.array([a0[1:] for a0 in a]).T;y=y*np.sign(x);x=np.abs(x);w=1/sy**2
        slope=loo(x,y,w);res=y-x*slope;rss=float(np.sum(w*res**2));xs=rng.normal(x,sx,(N,n));ys=rng.normal(x*slope,sy,(N,n));sim_slope=loo(xs,ys,w);sim_rss=np.sum(w*(ys-xs*sim_slope)**2,axis=1)
        p=float(np.mean(sim_rss>rss));op=np.minimum(1,np.mean((ys-xs*slope)**2>res**2,axis=0)*n);idx=np.flatnonzero(op<=.05) if p<.05 else np.array([],dtype=int)
        rp=v[26];reported_sig=rp<.05 if isinstance(rp,(int,float)) else rp=='<0.001';c['eligible']+=1;c['global_decision_match']+=int((p<.05)==reported_sig);c['reported_global_sig']+=int(reported_sig);c['sim_global_sig']+=int(p<.05);c['outlier_count_match']+=int(len(idx)==v[23]);c['reported_outlier_rows']+=int(v[23]>0);c['sim_outlier_rows']+=int(len(idx)>0)
        if isinstance(rp,(int,float)): c['numeric_global']+=1;c['global_abs_error_le_0_03']+=int(abs(p-rp)<=.03)
        row=dict(key=key(r),source_row=r['source_row'],nsnp=n,global_p_reported=rp,global_p_sim=p,global_mc_se=math.sqrt(p*(1-p)/N),reported_outlier_count=v[23],sim_outliers=[ids[i] for i in idx],outlier_p_adjusted=dict(zip(ids,map(float,op))),outlier_test_triggered=p<.05,compatible_subsets=[])
        if v[23]>0:
            e,l,h=map(float,re.fullmatch(r'([\d.]+) \(([\d.]+) to ([\d.]+)\)',v[24]).groups());matches=[]
            for subset in itertools.combinations(range(n),v[23]):
                keep=np.array([i for i in range(n) if i not in subset]);xx,yy,ww=x[keep],y[keep],w[keep];den=np.sum(ww*xx**2);b=float(np.sum(ww*xx*yy)/den);df=len(keep)-1;se=math.sqrt(float(np.sum(ww*(yy-b*xx)**2))/df/den);pt=float(2*t.sf(abs(b/se),df));pn=float(2*norm.sf(abs(b/se)))
                if match(math.exp(b),e):matches.append(dict(rsids=[ids[i] for i in subset],or_value=math.exp(b),se=se,p_t=pt,p_normal=pn,ci_normal=[math.exp(b-1.96*se),math.exp(b+1.96*se)],ci_normal_match=match(math.exp(b-1.96*se),l) and match(math.exp(b+1.96*se),h),p_t_match=match(pt,v[25]),p_normal_match=match(pn,v[25])))
            row['compatible_subsets']=matches;row['reported_distortion_p']=v[27];c['corrected_or_compatible']+=int(bool(matches));c['unique_corrected_or_subset']+=int(len(matches)==1);c['corrected_ci_compatible']+=int(any(m['ci_normal_match'] for m in matches));c['corrected_p_t_compatible']+=int(any(m['p_t_match'] for m in matches));c['corrected_p_normal_compatible']+=int(any(m['p_normal_match'] for m in matches));c['sim_subset_matches_candidate']+=int(any(set(m['rsids'])==set(row['sim_outliers']) for m in matches))
        rows.append(row)
    check(c['eligible']==278 and c['ineligible']==394 and c['reported_outlier_rows']==11,'coverage');out.mkdir(parents=True,exist_ok=False);raw=''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows).encode();(out/'presso_audit.jsonl').write_bytes(raw);rep=dict(status='EXPLORATORY_MONTE_CARLO_AND_SUBSET_AUDIT',source_sha256=SHA,row_sha256=digest(raw),seed=SEED,draws=N,counts=dict(c),historical_seed_verified=False,historical_package_verified=False,distortion_reproduced=False,independent_gwas_reproduced=False,production_promoted=False);(out/'report.json').write_text(json.dumps(rep,indent=2)+'\n');print(json.dumps(rep,indent=2))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
