"""Distortion audit under the current public MR-PRESSO resampling rule."""
import collections,hashlib,json,math,sys,zipfile
from pathlib import Path
import numpy as np
SOURCE='be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf'
PRESSO='67fc610c12c741b8ac19a9110f4e35637834e3d759c08d1cc79e6ccfdd4c7775'
SEED=20261130;N=100000
def require(ok,msg):
    if not ok: raise ValueError(msg)
def digest(b):return hashlib.sha256(b).hexdigest()
def compositions(n,k):
    if k==1:
        yield (n,);return
    for i in range(n+1):
        for rest in compositions(n-i,k-1):yield (i,)+rest
def run(source,presso,out):
    require(digest(source.read_bytes())==SOURCE and digest(presso.read_bytes())==PRESSO,'archive SHA')
    with zipfile.ZipFile(source) as z,zipfile.ZipFile(presso) as a:
        require(z.testzip() is None and a.testzip() is None,'CRC')
        manifest=json.loads(z.read('report.json'));prior=json.loads(a.read('report.json'))
        def load(n):
            raw=z.read(n+'.jsonl');rows=[json.loads(l) for l in raw.splitlines()];require(digest(raw)==manifest['files'][n]['sha256'] and len(rows)==manifest['files'][n]['rows'],n);return rows
        iv={(r['exposure'],r['rsid']):r['values'][4:6] for r in load('instruments')};g=collections.defaultdict(list)
        for r in load('snp_outcome_associations'):
            if r['available']:g[tuple(r[k] for k in ('exposure','outcome','cohort'))].append((r['rsid'],*iv[r['exposure'],r['rsid']],*r['values'][:2]))
        raw=a.read('presso_audit.jsonl');require(digest(raw)==prior['row_sha256'],'PRESSO rows SHA');rows=[json.loads(l) for l in raw.splitlines()]
    rng=np.random.default_rng(SEED);outrows=[];counts=collections.Counter()
    for r in rows:
        if not r['reported_outlier_count']:continue
        arr=g[tuple(r['key'])];ids=[i[0] for i in arr];x,sx,y,sy=np.array([i[1:] for i in arr]).T;w=1/sy**2;xx=w*x*x;xy=w*x*y
        require(len(r['compatible_subsets'])==1 and set(r['compatible_subsets'][0]['rsids'])==set(r['sim_outliers']),'subset lineage')
        oi=np.array([ids.index(i) for i in r['sim_outliers']]);keep=np.setdiff1d(np.arange(len(x)),oi);k=len(keep);draws=k-len(oi);require(draws>=0 and len(oi)==r['reported_outlier_count'],'sampling geometry')
        b=xy.sum()/xx.sum();bc=xy[keep].sum()/xx[keep].sum();require(bc!=0,'zero corrected effect');obs=(b-bc)/abs(bc)
        ii=np.concatenate([np.tile(oi,(N,1)),rng.choice(keep,(N,draws))],axis=1);bb=xy[ii].sum(axis=1)/xx[ii].sum(axis=1);p=float(np.mean(np.abs((b-bb)/np.abs(bb))>abs(obs)))
        prob=ties=total=0.;states=0
        for freq in compositions(draws,k):
            m=np.array(freq);q=math.factorial(draws)/math.prod(math.factorial(i) for i in freq)/k**draws
            br=(xy[oi].sum()+m@xy[keep])/(xx[oi].sum()+m@xx[keep]);d=abs((b-br)/abs(br)) if br else math.inf
            if math.isclose(d,abs(obs),rel_tol=1e-12,abs_tol=1e-12):ties+=q
            elif d>abs(obs):prob+=q
            total+=q;states+=1
        require(abs(total-1)<1e-9,'null probability mass');rp=r['reported_distortion_p'];num=isinstance(rp,(int,float));reported_sig=rp<.05 if num else rp=='<0.001';err=abs(p-rp) if num else None
        counts['rows']+=1;counts['numeric']+=num;counts['decision_match']+=int((p<.05)==reported_sig);counts['exact_decision_match']+=int((prob<.05)==reported_sig);counts['numeric_error_le_0_03']+=int(num and err<=.03);counts['censored_compatible']+=int(not num and rp=='<0.001' and p<.001);counts['reported_significant']+=reported_sig
        outrows.append(dict(key=r['key'],source_row=r['source_row'],nsnp=len(x),candidate_outliers=r['sim_outliers'],distortion_percent=float(obs*100),reported_p=rp,monte_carlo_p=p,monte_carlo_se=math.sqrt(p*(1-p)/N),numeric_abs_error=err,exact_null_p=prob,tie_probability=ties,exact_states=states,reported_significant=bool(reported_sig),simulation_significant=p<.05,exact_significant=prob<.05))
    require(counts['rows']==11 and counts['decision_match']==counts['exact_decision_match']==11 and counts['reported_significant']==5,'coverage and decisions');out.mkdir(parents=True,exist_ok=False);raw=''.join(json.dumps(r,allow_nan=False)+'\n' for r in outrows).encode();(out/'distortion.jsonl').write_bytes(raw)
    rep=dict(status='EXPLORATORY_DISTORTION_AUDIT',source_sha256=SOURCE,presso_sha256=PRESSO,row_sha256=digest(raw),seed=SEED,draws=N,counts=dict(counts),exact_null_rule='current public code: fixed outliers plus replacement draws from non-outliers; strict tail excluding numerical ties',historical_version_verified=False,exact_reported_p_reproduced=False,independent_gwas_reproduced=False,production_promoted=False);(out/'report.json').write_text(json.dumps(rep,indent=2)+'\n');print(json.dumps(rep,indent=2))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
