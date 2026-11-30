"""Recompute published MR estimates from pinned supplementary associations."""
import hashlib,json,math,sys,zipfile
from collections import Counter,defaultdict
from pathlib import Path

SHA="be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf"
PRIMARY="Combined UK Biobank and FinnGen cohort"
def require(ok,msg):
    if not ok: raise ValueError(msg)
def digest(x): return hashlib.sha256(x).hexdigest()
def key(r): return tuple(r[k] for k in ("exposure","outcome","cohort"))
def agrees(a,b): return abs(a-b)<=0.000500001
def run(source,out):
    require(digest(source.read_bytes())==SHA,"archive hash")
    with zipfile.ZipFile(source) as z:
        require(z.testzip() is None,"CRC")
        prior=json.loads(z.read("report.json"))
        def load(n):
            raw=z.read(n+".jsonl"); rows=[json.loads(x) for x in raw.splitlines()]
            require(digest(raw)==prior["files"][n]["sha256"] and len(rows)==prior["files"][n]["rows"],n+" provenance")
            return rows
        instruments=load("instruments"); associations=load("snp_outcome_associations"); published=load("mr_results")
    iv={(r["exposure"],r["rsid"]):r["values"][4] for r in instruments}
    grouped=defaultdict(list)
    for r in associations:
        if r["available"]: grouped[key(r)].append((iv[r["exposure"],r["rsid"]],*r["values"][:2]))
    require(len(grouped)==len(published)==672,"coverage")
    counts=Counter(); rows=[]; primary=[]
    for r in published:
        a=grouped[key(r)]; n=len(a)
        require(n==r["values"][6] and all(s>0 for x,y,s in a),"NSNP or SE")
        den=sum(x*x/s**2 for x,y,s in a)
        require(den>0,"zero information")
        b=sum(x*y/s**2 for x,y,s in a)/den
        q=sum((y-b*x)**2/s**2 for x,y,s in a)
        phi=max(1,q/(n-1)) if n>1 else 1
        se=math.sqrt(phi/den); p=math.erfc(abs(b/se)/math.sqrt(2))
        est,lo,hi=math.exp(b),math.exp(b-1.96*se),math.exp(b+1.96*se)
        lo2,hi2=math.exp(b-1.95996398454*se),math.exp(b+1.95996398454*se)
        ok_or=agrees(est,r["ivw_or"]); ok_ci=agrees(lo,r["ci_lower"]) and agrees(hi,r["ci_upper"])
        ok_p=agrees(p,r["p_exact"]) if r["p_exact"] is not None else p<r["p_upper_bound"]
        counts["wald" if n==1 else "ivw"]+=1
        counts["or_round_match"]+=ok_or
        counts["ci_round_match"]+=ok_ci
        counts["ci_exact_normal_quantile_match"]+=agrees(lo2,r["ci_lower"]) and agrees(hi2,r["ci_upper"])
        counts["p_numeric_match" if r["p_exact"] is not None else "p_censored_compatible"]+=ok_p
        if r["p_exact"] is not None:
            for label,factor in [("fixed",1),("floored",phi),("unbounded",q/(n-1) if n>1 else 1)]:
                s=math.sqrt(factor/den)
                v=math.erfc(abs(b/s)/math.sqrt(2)) if s else (0 if b else 1)
                counts[label+"_p_error_le_0_001"]+=abs(v-r["p_exact"])<=.001
        if r["cohort"]==PRIMARY: primary.append((p,r["exposure"],r["outcome"]))
        rows.append(dict(exposure=r["exposure"],outcome=r["outcome"],cohort=r["cohort"],source_row=r["source_row"],source_sha256=r["source_sha256"],nsnp=n,beta=b,se=se,q=q,phi=phi,or_recomputed=est,ci_lower_recomputed=lo,ci_upper_recomputed=hi,p_recomputed=p,or_reported=r["ivw_or"],ci_lower_reported=r["ci_lower"],ci_upper_reported=r["ci_upper"],p_reported=r["p_exact"],p_reported_upper_bound=r["p_upper_bound"],or_round_match=ok_or,ci_round_match=ok_ci,p_compatible=ok_p))
    require(counts["wald"]==59 and counts["ivw"]==613,"model counts")
    require(counts["or_round_match"]==counts["ci_round_match"]==672,"OR/CI")
    require(counts["p_numeric_match"]==666 and counts["p_censored_compatible"]==6,"P compatibility")
    require(len(primary)==308,"family")
    significant=[dict(p=p,exposure=x,outcome=y) for p,x,y in sorted(primary) if p<.05/308]
    require(sum(p<.05 for p,x,y in primary)==18 and len(significant)==2,"primary thresholds")
    out.mkdir(parents=True,exist_ok=False)
    path=out/"recomputed_mr.jsonl"
    path.write_text("".join(json.dumps(r,allow_nan=False)+"\n" for r in rows))
    report=dict(status="PUBLISHED_SUPPLEMENT_ESTIMATE_RECOMPUTATION_PASS",source_archive_sha256=SHA,rows=len(rows),row_sha256=digest(path.read_bytes()),counts=dict(counts),ci_critical_value=1.96,absolute_rounding_tolerance=0.000500001,primary_nominal=18,primary_bonferroni_threshold=.05/308,primary_bonferroni=significant,reported_censored_p_not_exactly_verified=True,independent_raw_gwas_reproduced=False,historical_software_version_verified=False,sensitivity_methods_reproduced=False,production_promoted=False)
    (out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__": run(Path(sys.argv[1]),Path(sys.argv[2]))
