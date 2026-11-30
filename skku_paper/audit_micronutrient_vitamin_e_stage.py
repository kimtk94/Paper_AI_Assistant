"""Separate nominal cohort N, rounded input strength and P-derived diagnostic."""
import hashlib,json,math,sys,zipfile
from pathlib import Path
from statistics import NormalDist
def sha(b): return hashlib.sha256(b).hexdigest()
def run(src,out):
    assert sha(src.read_bytes())=="88db7cdcbe47a4180c597d385a81aa8f7fbc30495188064794352ab801476a6d"
    with zipfile.ZipFile(src) as z:
        assert z.testzip() is None
        report=json.loads(z.read("report.json"))
        data=z.read("source_rounding.jsonl")
        assert sha(data)==report["output_sha256"]
        rows=[json.loads(x) for x in data.splitlines()]
    cohort={"ATBC":4014,"PLCO":992,"NHS":2775}
    n_partial=cohort["ATBC"]+cohort["PLCO"]
    n_nominal=sum(cohort.values())
    source={"rs11057830":(0.03,0.01,8.2e-9),"rs2108622":(0.03,0.01,1.4e-10),"rs964184":(0.04,0.01,7.8e-12)}
    result=[]
    for row in rows:
        if row["exposure"]!="Vitamin E":continue
        b,s,p=source[row["rsid"]]
        assert (float(row["source_beta_text"]),float(row["source_se_text"]),row["source_p"])==(b,s,p)
        assert row["mr_n"]==n_partial and row["mr_p"]==p
        f=(b/s)**2
        z=NormalDist().inv_cdf(p/2)
        assert math.isclose(math.erfc(abs(z)/math.sqrt(2)),p,rel_tol=1e-10)
        fz=z*z
        result.append(dict(rsid=row["rsid"],published_beta=b,published_se=s,published_p=p,reported_n=n_partial,combined_nominal_n=n_nominal,actual_snp_n=None,rounded_f=f,p_implied_z_squared=fz,rounded_f_below_10=f<10,p_implied_z_squared_below_10=fz<10,original_formula_r2=f/(f+n_partial),nominal_n_only_r2_scenario=f/(f+n_nominal),conditional_p_and_nominal_n_r2_scenario=fz/(fz+n_nominal),raw_gwas_verified=False))
    assert len(result)==3 and len({x["rsid"] for x in result})==3
    assert sum(x["rounded_f_below_10"] for x in result)==2
    assert not any(x["p_implied_z_squared_below_10"] for x in result)
    out.mkdir(parents=True,exist_ok=False)
    b="".join(json.dumps(x,sort_keys=True,allow_nan=False)+"\n" for x in result).encode()
    (out/"vitamin_e_stage.jsonl").write_bytes(b)
    summary=dict(status="N_STAGE_MISMATCH_HOLD",source_doi="10.1093/hmg/ddr296",source_locator="Table 1 cohort totals; Table 2 combined meta-analysis rows",source_transcription="manual primary publication table extraction; CI verifies arithmetic only",cohort_nominal_n=cohort,reported_n=n_partial,combined_nominal_n=n_nominal,nominal_difference=n_nominal-n_partial,actual_snp_n_verified=False,source_p_matches=3,rounded_weak_flags=2,p_implied_weak_flags=0,p_implied_diagnostic_assumption="two-sided standard-normal Wald P; not independent F verification",r2_scenarios_not_corrected_estimates=True,raw_gwas_verified=False,score=None,output_sha256=sha(b))
    (out/"report.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
