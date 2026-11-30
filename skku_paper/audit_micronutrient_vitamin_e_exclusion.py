"""Published supplement sensitivity scenario; no independent GWAS or causal claim."""
import hashlib,json,math,sys,zipfile
from collections import defaultdict,Counter
from pathlib import Path
def sha(b): return hashlib.sha256(b).hexdigest()
def key(r): return (r["outcome"],r["cohort"])
def fit(a):
    n=len(a)
    assert n and all(s>0 for _,x,y,s in a)
    den=sum(x*x/s**2 for _,x,y,s in a)
    b=sum(x*y/s**2 for _,x,y,s in a)/den
    q=sum((y-b*x)**2/s**2 for _,x,y,s in a)
    se=math.sqrt((max(1,q/(n-1)) if n>1 else 1)/den)
    return dict(nsnp=n,beta=b,se=se,or_value=math.exp(b),ci_lower=math.exp(b-1.96*se),ci_upper=math.exp(b+1.96*se),p=math.erfc(abs(b/se)/math.sqrt(2)),method="Wald" if n==1 else "IVW_floored_dispersion")
def run(src,stage,out):
    assert sha(src.read_bytes())=="be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf"
    assert sha(stage.read_bytes())=="a7f3d129b7aa52a099dee576c064ba23541bf320017ec7603ce384c5231edece"
    with zipfile.ZipFile(stage) as z:
        assert z.testzip() is None
        b=z.read("vitamin_e_stage.jsonl")
        assert sha(b)==json.loads(z.read("report.json"))["output_sha256"]
        stage_rows=[json.loads(l) for l in b.splitlines()]
        exclude={r["rsid"] for r in stage_rows if r["rounded_f_below_10"]}
        assert exclude=={"rs11057830","rs2108622"}
    with zipfile.ZipFile(src) as z:
        assert z.testzip() is None
        manifest=json.loads(z.read("report.json"))
        def load(n):
            b=z.read(n+".jsonl");rows=[json.loads(l) for l in b.splitlines()]
            assert sha(b)==manifest["files"][n]["sha256"] and len(rows)==manifest["files"][n]["rows"]
            return [r for r in rows if r["exposure"]=="Vitamin E"]
        iv={r["rsid"]:r["values"][4] for r in load("instruments")}
        associations=load("snp_outcome_associations")
        published=load("mr_results")
    assert len(iv)==3 and len(associations)==144 and len(published)==48
    groups=defaultdict(list)
    for r in associations:
        if r["available"]:groups[key(r)].append((r["rsid"],iv[r["rsid"]],*r["values"][:2]))
    counts=Counter();rows=[]
    for r in published:
        a=groups[key(r)]
        base=fit(a)
        assert base["nsnp"]==r["values"][6]
        assert all(abs(base[k]-r[v])<=.000500001 for k,v in [("or_value","ivw_or"),("ci_lower","ci_lower"),("ci_upper","ci_upper"),("p","p_exact")])
        remaining=[x for x in a if x[0] not in exclude]
        after=fit(remaining) if remaining else None
        counts["total"]+=1;counts["baseline_nominal"]+=base["p"]<.05
        counts["available" if after else "blocked"]+=1
        row=dict(outcome=r["outcome"],cohort=r["cohort"],source_row=r["source_row"],baseline=base,after=after,excluded_available=[x[0] for x in a if x[0] in exclude],remaining_rsids=[x[0] for x in remaining],status="SCENARIO_WALD" if after else "NO_REMAINING_ASSOCIATION")
        if after:
            counts["after_nominal"]+=after["p"]<.05
            counts["direction_flip"]+=base["beta"]*after["beta"]<0
            counts["nominal_lost"]+=base["p"]<.05<=after["p"]
            counts["nominal_gained"]+=after["p"]<.05<=base["p"]
        rows.append(row)
    assert len({(x["outcome"],x["cohort"]) for x in rows})==48
    assert dict(counts)==dict(total=48,baseline_nominal=2,available=39,blocked=9,after_nominal=0,direction_flip=11,nominal_lost=2,nominal_gained=0)
    out.mkdir(parents=True,exist_ok=False)
    b="".join(json.dumps(r,sort_keys=True,allow_nan=False)+"\n" for r in rows).encode()
    (out/"vitamin_e_exclusion.jsonl").write_bytes(b)
    report=dict(status="PUBLISHED_INPUT_EXCLUSION_SCENARIO_PASS",counts=dict(counts),excluded_rsids=sorted(exclude),threshold=.05,threshold_type="nominal_not_multiple_testing_corrected",raw_gwas_verified=False,weak_status_adjudicated=False,single_snp_pleiotropy_tests_available=False,score=None,output_sha256=sha(b))
    (out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
