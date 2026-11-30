"""Published weighted median point estimates and exploratory seeded bootstrap."""
import hashlib,json,math,re,sys,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.special import ndtr
SHA='be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf'
SEED=20261130
NBOOT=10000
def check(ok,msg):
    if not ok: raise ValueError(msg)
def digest(raw): return hashlib.sha256(raw).hexdigest()
def key(r): return tuple(r[k] for k in ('exposure','outcome','cohort'))
def med(a,w):
    i=np.argsort(a);w=w[i];return float(np.interp(.5,(np.cumsum(w)-w/2)/sum(w),a[i]))
def boot(x,sx,y,sy,w,rng):
    xs=rng.normal(x,sx,(NBOOT,len(x)));ys=rng.normal(y,sy,(NBOOT,len(x)))
    a=ys/xs;i=np.argsort(a,axis=1);aa=np.take_along_axis(a,i,axis=1);ww=w[i]
    p=(np.cumsum(ww,axis=1)-ww/2)/sum(w);j=np.clip(np.sum(p<.5,axis=1),1,len(x)-1);ii=np.arange(NBOOT)
    v=aa[ii,j-1]+(.5-p[ii,j-1])/(p[ii,j]-p[ii,j-1])*(aa[ii,j]-aa[ii,j-1])
    v=np.where(.5<p[:,0],aa[:,0],np.where(.5>p[:,-1],aa[:,-1],v))
    check(np.all(np.isfinite(v)),'nonfinite bootstrap')
    return float(np.std(v,ddof=1)),int(np.sum(np.any(xs*x<=0,axis=1)))
def run(src,out):
    check(digest(src.read_bytes())==SHA,'archive digest')
    with zipfile.ZipFile(src) as z:
        check(z.testzip() is None,'CRC');prior=json.loads(z.read('report.json'))
        def load(n):
            b=z.read(n+'.jsonl');r=[json.loads(l) for l in b.splitlines()];check(digest(b)==prior['files'][n]['sha256'] and len(r)==prior['files'][n]['rows'],n);return r
        iv={(r['exposure'],r['rsid']):r['values'][4:6] for r in load('instruments')};g=defaultdict(list)
        for r in load('snp_outcome_associations'):
            if r['available']:g[key(r)].append((*iv[r['exposure'],r['rsid']],*r['values'][:2]))
        published=load('mr_results')
    rng=np.random.default_rng(SEED);c=Counter();rows=[]
    for r in published:
        v=r['values'];x,sx,y,sy=np.array(g[key(r)]).T;check(len(x)==v[6] and np.all(x!=0) and np.all(sx>0) and np.all(sy>0),'input')
        if v[13]=='NA':check(len(x)<3,'eligibility');c['ineligible']+=1;continue
        check(len(x)>=3,'eligible');e,l,h=map(float,re.fullmatch(r'([\d.]+) \(([\d.]+) to ([\d.]+)\)',v[13]).groups());a=y/x;w1=x*x/sy**2;w2=1/(sy**2/x**2+y**2*sx**2/x**4)
        b=med(a,w2);est=math.exp(b);first=math.exp(med(a,w1));se,flip=boot(x,sx,y,sy,w2,rng);p=float(2*ndtr(-abs(b/se)));pl=v[14]
        c['eligible']+=1;c['first_order_match']+=int(abs(first-e)<=.000500001);c['second_order_match']+=int(abs(est-e)<=.000500001)
        if isinstance(pl,(float,int)):
            err=abs(p-pl);c['numeric_p']+=1
            for t in (.000500001,.02,.05):c[f'p_error_le_{t}']+=int(err<=t)
        else:
            check(pl in ('<0.001','>0.999'),'p interval');err=None;c['censored_p']+=1;c['censored_compatible']+=int(p<.001 if pl=='<0.001' else p>.999)
        rows.append(dict(key=key(r),source_row=r['source_row'],nsnp=len(x),or_reported=e,or_recomputed=est,first_order_or=first,reported_ci=[l,h],bootstrap_se=se,bootstrap_log_ci=[b-1.96*se,b+1.96*se],p_reported=pl,p_recomputed=p,p_abs_error=err,bootstrap_exposure_sign_flip_draws=flip,source_sha256=r['source_sha256']))
    check(c['eligible']==327 and c['ineligible']==345 and c['second_order_match']==327 and c['first_order_match']==98,'point estimate regression')
    out.mkdir();raw=''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows).encode();(out/'weighted_median.jsonl').write_bytes(raw)
    report=dict(status='POINT_ESTIMATE_REPRODUCTION_PASS_BOOTSTRAP_EXPLORATORY',source_sha256=SHA,row_sha256=digest(raw),seed=SEED,nboot=NBOOT,counts=dict(c),historical_rng_and_nboot_verified=False,exact_bootstrap_reproduction=False,independent_raw_gwas_reproduced=False,production_promoted=False)
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
