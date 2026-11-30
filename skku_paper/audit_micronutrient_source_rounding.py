"""Audit source-publication precision; never infer raw GWAS verification."""
import sys, json, math, hashlib, zipfile
from pathlib import Path
SOURCE={
"rs10491003":("Calcium","0.027","0.005",4.8e-9,"https://pmc.ncbi.nlm.nih.gov/articles/PMC3778004/","Table 1 combined",60040),
"rs13146355":("Magnesium","-0.005","0.001",6.27e-13,"https://pmc.ncbi.nlm.nih.gov/articles/PMC2916845/","Combined discovery and replication table",None),
"rs448378":("Magnesium","-0.004","0.001",1.25e-8,"https://pmc.ncbi.nlm.nih.gov/articles/PMC2916845/","Combined discovery and replication table",None),
"rs11057830":("Vitamin E","0.03","0.01",8.2e-9,"https://doi.org/10.1093/hmg/ddr296","Table 2 combined meta-analysis",None),
"rs2108622":("Vitamin E","0.03","0.01",1.4e-10,"https://doi.org/10.1093/hmg/ddr296","Table 2 combined meta-analysis",None),
"rs964184":("Vitamin E","0.04","0.01",7.8e-12,"https://doi.org/10.1093/hmg/ddr296","Table 2 combined meta-analysis",None),
}
def half_unit(s):
    return 0.5*10**(-len(s.split(".")[1]))
def bounds(beta,se):
    b,s=abs(float(beta)),float(se)
    db,ds=half_unit(beta),half_unit(se)
    assert s>ds
    lo=max(0,b-db)/(s+ds)
    hi=(b+db)/(s-ds)
    return math.erfc(hi/math.sqrt(2)),math.erfc(lo/math.sqrt(2))
def main():
    p=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    sha=hashlib.sha256(p.read_bytes()).hexdigest()
    assert sha=="adc72444341c3485c0fc29e65fd75874e629d4fe51abca699be6d49aa7c893d9"
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        report=json.loads(z.read("report.json"))
        for name,m in report["files"].items():
            data=z.read(name+".jsonl")
            assert hashlib.sha256(data).hexdigest()==m["sha256"]
            assert len(data.splitlines())==m["rows"]
        rows=[json.loads(x) for x in z.read("strength_exceptions.jsonl").splitlines()]
    assert len(rows)==len(SOURCE)==len({x["rsid"] for x in rows})
    results=[]
    for r in rows:
        exp,b,s,p,url,locator,n=SOURCE[r["rsid"]]
        assert exp==r["exposure"]
        match=math.isclose(p,r["p_reported"],rel_tol=1e-12)
        low,high=bounds(b,s)
        results.append({"rsid":r["rsid"],"exposure":exp,"source_beta_text":b,"source_se_text":s,"source_p":p,"mr_p":r["p_reported"],"source_url":url,"locator":locator,"source_n":n,"mr_n":r["n"],"p_matches":match,"p_min":low,"p_max":high,"rounding_compatible":low<=p<=high,"raw_gwas_verified":False,"source_stage_n_verified":n is not None})
    assert all(x["p_matches"] and x["rounding_compatible"] for x in results)
    data="".join(json.dumps(x,sort_keys=True)+"\n" for x in results)
    (out/"source_rounding.jsonl").write_text(data)
    (out/"report.json").write_text(json.dumps({"status":"SOURCE_PUBLICATION_P_MATCH_ROUNDING_COMPATIBLE","rows":len(results),"source_p_matches":sum(x["p_matches"] for x in results),"rounding_compatible":sum(x["rounding_compatible"] for x in results),"source_extraction":"manual published table transcription; CI validates arithmetic, not live source retrieval","source_stage_n_verified":1,"raw_gwas_verified":False,"weak_instrument_resolved":False,"score":None,"input_sha256":sha,"output_sha256":hashlib.sha256(data.encode()).hexdigest()},indent=2)+"\n")
if __name__=="__main__":
    main()
