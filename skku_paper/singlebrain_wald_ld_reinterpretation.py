"""Reinterpret frozen Wald screen with reference LD; no post-hoc discovery correction."""
import argparse,collections,hashlib,json,math,pathlib,zipfile
WALD="c2bd7d090f31a16dad9a504efa7e99c10791f75779d2692d794f144ddaf14740"
LD="2b0f0be1f48d012c03334975e0d9c115531db00b28d08b55431706c04706e35e"
POPS={"CEU","GBR","CHB","JPT","CHS","KHV","CDX"}
HITS={("ABO","Ext4","rs673578"),("ABO","Ext8","rs557317"),("FURIN","Ext","rs8039305")}
def check(x,m):
    if not x: raise ValueError(m)
def read(path,expected):
    check(len(expected)==64 and all(x in "0123456789abcdef" for x in expected),"invalid pinned SHA256 constant")
    actual=hashlib.sha256(path.read_bytes()).hexdigest()
    print(json.dumps(dict(archive=path.name,bytes=path.stat().st_size,expected_sha256=expected,actual_sha256=actual,match=actual==expected)),flush=True)
    check(actual==expected,"archive digest "+path.name)
    with zipfile.ZipFile(path) as z:
        check(z.testzip() is None,"CRC")
        return {n:json.loads(z.read(n)) for n in z.namelist() if n.endswith(".json")}
def near(a,b):
    return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-14)
def run(wald,ld,out):
    w=read(wald,WALD); l=read(ld,LD)["report.json"]; r=w["report.json"]; rows=w["ratios.json"]
    check(r["status"]=="EXPLORATORY_WALD_SCREEN_COMPLETE" and len(rows)==108 and r["family"]==108 and not r["production_promoted"],"Wald scope")
    check(l["status"]=="EXPLORATORY_REFERENCE_LD_COMPLETE" and set(l["populations"])==POPS and not l["production_promoted"] and not l["matched_cohort_ld_verified"],"LD scope")
    check({(v["rsid"],v["pos"],v["ref"],v["target_alt"]) for v in l["variants"]}=={("rs673578",133262454,"T","G"),("rs557317",133281464,"A","C")},"LD identity")
    replays={}
    for pop,m in l["populations"].items():
        x=m["ref_target_only"]; a,b,c,d=x["counts_00_01_10_11"]
        check(x["status"]=="REFERENCE_LD_REPORTED" and sum((a,b,c,d))==2*x["n_included"],"LD counts")
        rr=(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
        check(near(rr,x["r2"]) and rr>=.7,"LD replay")
        replays[pop]=rr
    keys={(x["gene"],x["cell"],x["variant"]["rsid"],x["study"]) for x in rows}
    check(len(keys)==108,"unique link keys")
    valid=[x for x in rows if x["status"]=="EXPLORATORY_RATIO"]
    check(collections.Counter(x["study"] for x in valid)=={"EUR_AIS":48,"EAS_AIS":42},"valid scope")
    hits=[]
    for x in valid:
        bx,by,sx,sy=[x[k] for k in ("beta_x","beta_y","se_x","se_y")]
        check(all(math.isfinite(v) for v in (bx,by,sx,sy)) and bx!=0 and sx>0 and sy>0,"numeric")
        check(x["effect_allele"]==x["variant"][x["orientation"].lower()],"allele orientation label")
        ratio=by/bx; se=math.hypot(sy/abs(bx),by*sx/(bx*bx))
        p=math.erfc(abs(ratio)/se/math.sqrt(2)); adj=min(1,108*p)
        for a,b in ((ratio,x["ratio"]),(se,x["se_delta_zero_covariance"]),(p,x["p_delta_zero_covariance"]),(adj,x["p_bonferroni_108_delta_zero_covariance"])):
            check(near(a,b),"Wald replay")
        if adj<.05:
            check(x["study"]=="EUR_AIS","hit ancestry")
            hits.append(dict(gene=x["gene"],cell=x["cell"],rsid=x["variant"]["rsid"],effect_allele=x["effect_allele"],beta_x=bx,beta_y=by,se_x=sx,se_y=sy,ratio=ratio,se=se,p_adjusted=adj,f_proxy=x["f_proxy"],ci95=[ratio-1.959964*se,ratio+1.959964*se],signal_group="ABO_CORRELATED_REFERENCE" if x["gene"]=="ABO" else "FURIN_SINGLE_LEAD"))
    check({(x["gene"],x["cell"],x["rsid"]) for x in hits}==HITS and len(hits)==3,"frozen hit set")
    report=dict(status="EXPLORATORY_WALD_LD_REINTERPRETATION_COMPLETE",family=108,computed=90,held=18,replayed=90,significant_rows=3,descriptive_gene_groups=2,independent_signals_verified=0,ld_r2=replays,hits=hits,site_filter_pass_verified=l["site_filter_pass_verified"],matched_cohort_ld_verified=False,conditional_analysis_performed=False,coloc_performed=False,causal_mr_validated=False,production_promoted=False,scope="Post-readout descriptive grouping only; preserve all 108 tests, do not recalculate multiplicity or select a lead by outcome significance. Separate cell exposures, no pooled effect or independent replication. FURIN single lead does not prove locus independence. Orientation labels replayed; upstream raw GWAS harmonization not independently audited here.")
    out.mkdir(parents=True,exist_ok=False);(out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n");print(json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--wald",type=pathlib.Path,required=True);p.add_argument("--ld",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();run(a.wald,a.ld,a.out)
