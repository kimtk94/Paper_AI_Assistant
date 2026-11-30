"""Audit published MR-Egger and heterogeneity estimates, not independent GWAS."""
import hashlib,json,math,re,sys,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import chi2,t
SHA="be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf"
def require(ok,msg):
    if not ok: raise ValueError(msg)
def digest(x): return hashlib.sha256(x).hexdigest()
def key(r): return tuple(r[k] for k in ("exposure","outcome","cohort"))
def match(x,y,tol=.000500001): return abs(x-y)<=tol
def p_match(x,y):
    if isinstance(y,(int,float)): return match(x,y)
    if y=="<0.001": return x<.001
    if y==">0.999": return x>.999
    raise ValueError(f"unexpected p-value {y}")
def run(source,out):
    require(digest(source.read_bytes())==SHA,"source SHA")
    with zipfile.ZipFile(source) as z:
        require(z.testzip() is None,"CRC")
        prior=json.loads(z.read("report.json"))
        def load(n):
            raw=z.read(n+".jsonl")
            rows=[json.loads(x) for x in raw.splitlines()]
            require(digest(raw)==prior["files"][n]["sha256"] and len(rows)==prior["files"][n]["rows"],n)
            return rows
        iv={(r["exposure"],r["rsid"]):r["values"][4] for r in load("instruments")}
        grouped=defaultdict(list)
        for r in load("snp_outcome_associations"):
            if r["available"]: grouped[key(r)].append((iv[r["exposure"],r["rsid"]],*r["values"][:2]))
        published=load("mr_results")
    require(len(grouped)==len(published)==672,"coverage")
    c=Counter(); rows=[]; discrepancy=[]
    for r in published:
        v=r["values"]; x,y,s=np.array(grouped[key(r)],dtype=float).T; n=len(x)
        require(n==v[6] and np.all(s>0),"NSNP and SE")
        row=dict(exposure=r["exposure"],outcome=r["outcome"],cohort=r["cohort"],source_row=r["source_row"],source_sha256=r["source_sha256"],nsnp=n,ivw=None,egger=None)
        if n>1:
            w=1/s**2; b=np.sum(w*x*y)/np.sum(w*x*x); q=float(np.sum(w*(y-b*x)**2)); qp=float(chi2.sf(q,n-1))
            i2=100*max(0,1-(n-1)/q) if q>0 else 0
            ok_i=match(i2,v[15],.500001); ok_p=p_match(qp,v[16])
            c["ivw_eligible"]+=1;c["ivw_i2_match"]+=ok_i;c["ivw_qp_compatible"]+=ok_p
            row["ivw"]=dict(q=q,df=n-1,q_p=qp,i2=i2,i2_reported=v[15],q_p_reported=v[16],i2_match=bool(ok_i),q_p_match=bool(ok_p))
        else: require(v[15]=="NA","unexpected single-IV I2")
        if n>=3:
            require(v[17]!="NA","missing reported Egger")
            y=y*np.sign(x);x=np.abs(x)
            X=np.column_stack((np.ones(n),x)); cov=np.linalg.inv(X.T@(w[:,None]*X)); beta=cov@(X.T@(w*y))
            q=float(np.sum(w*(y-X@beta)**2)); se=np.sqrt(np.diag(cov)*max(1,q/(n-2)))
            p=2*t.sf(np.abs(beta/se),n-2); qp=float(chi2.sf(q,n-2))
            est,lo,hi=map(float,np.exp([beta[1],beta[1]-1.96*se[1],beta[1]+1.96*se[1]]))
            reported=re.fullmatch(r"([\d.]+) \(([\d.]+) to ([\d.]+)\)",v[17])
            require(reported is not None,"Egger CI format")
            e,l,h=map(float,reported.groups())
            flags=dict(egger_or_match=match(est,e),egger_ci_match=match(lo,l) and match(hi,h),egger_slope_p_match=p_match(float(p[1]),v[18]),egger_intercept_match=match(float(beta[0]),v[19]),egger_intercept_p_match=p_match(float(p[0]),v[20]),egger_q_match=match(q,v[21],.005000001),egger_q_p_match=p_match(qp,v[22]))
            c["egger_eligible"]+=1
            for name,ok in flags.items(): c[name]+=int(ok)
            row["egger"]=dict(intercept=float(beta[0]),slope=float(beta[1]),se_intercept=float(se[0]),se_slope=float(se[1]),intercept_p=float(p[0]),slope_p=float(p[1]),q=q,q_df=n-2,q_p=qp,or_recomputed=est,ci_lower=lo,ci_upper=hi,or_reported=e,ci_lower_reported=l,ci_upper_reported=h,**flags)
            if not flags["egger_ci_match"]: discrepancy.append(dict(key=key(r),source_row=r["source_row"],reported_upper=h,recomputed_upper=hi,absolute_error=abs(hi-h),relative_error=abs(hi-h)/h,status="ABSOLUTE_TOLERANCE_MISMATCH"))
        else: require(v[17]=="NA","unexpected Egger")
        rows.append(row)
    require(c["ivw_eligible"]==c["ivw_i2_match"]==c["ivw_qp_compatible"]==613,"IVW heterogeneity")
    require(c["egger_eligible"]==327,"Egger eligibility")
    for name in ("egger_or_match","egger_slope_p_match","egger_intercept_match","egger_intercept_p_match","egger_q_match","egger_q_p_match"): require(c[name]==327,name)
    require(c["egger_ci_match"]==326 and len(discrepancy)==1,"CI discrepancy boundary")
    out.mkdir(parents=True,exist_ok=False)
    raw="".join(json.dumps(r,allow_nan=False)+"\n" for r in rows).encode()
    (out/"sensitivity.jsonl").write_bytes(raw)
    report=dict(status="PUBLISHED_EGGER_HETEROGENEITY_AUDIT_PASS_WITH_CI_EXCEPTION",rows=len(rows),source_sha256=SHA,row_sha256=digest(raw),counts=dict(c),ci_discrepancies=discrepancy,q_reporting="S3 Q matches Egger residual Q, not IVW Q; IVW I2 and Q p-value separately audited",censored_p_values_interval_compatible_only=True,independent_raw_gwas_reproduced=False,weighted_median_reproduced=False,mr_presso_reproduced=False,historical_software_version_verified=False,production_promoted=False)
    (out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__": run(Path(sys.argv[1]),Path(sys.argv[2]))
