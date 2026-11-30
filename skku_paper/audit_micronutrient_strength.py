"""Recompute reported instrument strength and R2; retain P-value discrepancies."""
import collections,hashlib,io,json,math,sys,zipfile
from decimal import Decimal
from pathlib import Path
import xml.etree.ElementTree as ET
SOURCE="be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf"
METHODS="d3a4612a5f570f235e09a7532d002f0b112d989f5152b2830ac05920bdcc8ac7"
DOCX="2d0093ba9af37841082a21e4379868dea3b5bad70d9699336ab946acb4c65a16"
def check(ok,msg):
    if not ok:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def rounding_match(calc,reported):
    tol=float(Decimal("0.5")*Decimal(10)**Decimal(str(reported)).as_tuple().exponent)
    return abs(calc-reported)<=tol+1e-12
def run(src,methods,out):
    check(sha(src.read_bytes())==SOURCE and sha(methods.read_bytes())==METHODS,"archive provenance")
    with zipfile.ZipFile(methods) as z:
        check(z.testzip() is None,"methods CRC");b=z.read("author_supplement.docx");check(sha(b)==DOCX,"DOCX SHA")
        with zipfile.ZipFile(io.BytesIO(b)) as doc:
            check(doc.testzip() is None,"DOCX CRC")
            root=ET.fromstring(doc.read("word/document.xml"))
            ns={"m":"http://schemas.openxmlformats.org/officeDocument/2006/math","w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
            formulas=["".join(t.text or "" for t in m.findall(".//m:t",ns)) for m in root.findall(".//m:oMath",ns)]
            check(len(formulas)==2 and any("MAF" in f and "N" in f for f in formulas) and any("F=" in f for f in formulas),"formula presence")
    with zipfile.ZipFile(src) as z:
        check(z.testzip() is None,"source CRC");manifest=json.loads(z.read("report.json"))
        def load(n):
            raw=z.read(n+".jsonl");rows=[json.loads(l) for l in raw.splitlines()];check(sha(raw)==manifest["files"][n]["sha256"] and len(rows)==manifest["files"][n]["rows"],n);return rows
        iv=load("instruments");ex=load("exposure_gwas")
    g=collections.defaultdict(list);rows=[];issues=[]
    for r in iv:
        v=r["values"];beta,se,p,n,rf,rr=v[4:10];check(se>0 and n>0 and 0<p<=1,"input")
        f=(beta/se)**2;r2=f/(f+n);pz=math.erfc(abs(beta/se)/math.sqrt(2))
        row=dict(exposure=r["exposure"],rsid=r["rsid"],source_row=r["source_row"],source_sha256=r["source_sha256"],beta=beta,se=se,n=n,f_reported=rf,f_recomputed=f,r2_reported=rr,r2_recomputed=r2,p_reported=p,p_normal_from_displayed_beta_se=pz,weak=f<10,significance_discrepancy=(p<5e-8)!=(pz<5e-8))
        check(abs(f-rf)<=1e-8 and abs(r2-rr)<=1e-12,"S2 F/R2 mismatch")
        rows.append(row);g[r["exposure"]].append(row)
        if row["weak"] or row["significance_discrepancy"]:issues.append(row)
    groups=[]
    for r in ex:
        v=r["values"];a=g[v[0]];check(len(a)==v[7],"S1 NSNP")
        f=sum(x["f_recomputed"] for x in a)/len(a);r2=sum(x["r2_recomputed"] for x in a)
        check(rounding_match(f,v[8]),"S1 mean F");numeric=isinstance(v[9],(int,float))
        if numeric:check(rounding_match(r2,v[9]),"S1 R2")
        groups.append(dict(exposure=v[0],source_row=r["source_row"],source_sha256=r["source_sha256"],nsnp=len(a),mean_f_reported=v[8],mean_f_recomputed=f,r2_reported=v[9],sum_r2_recomputed=r2,r2_numeric_comparison=numeric,weak_snps=sum(x["weak"] for x in a),p_discrepancies=sum(x["significance_discrepancy"] for x in a)))
    check(len(rows)==55 and len(groups)==14 and sum(x["r2_numeric_comparison"] for x in groups)==13,"coverage")
    check(sum(x["weak"] for x in rows)==2 and sum(x["significance_discrepancy"] for x in rows)==6,"exceptions")
    out.mkdir(parents=True,exist_ok=False);files={}
    for name,records in [("snp_strength",rows),("exposure_strength",groups),("strength_exceptions",issues)]:
        raw="".join(json.dumps(r,allow_nan=False)+"\n" for r in records).encode();(out/(name+".jsonl")).write_bytes(raw);files[name]=dict(rows=len(records),sha256=sha(raw))
    rep=dict(status="PUBLISHED_STRENGTH_ARITHMETIC_PASS_WITH_P_VALUE_FLAGS",source_sha256=SOURCE,methods_sha256=METHODS,files=files,snp_f_matches=55,snp_r2_matches=55,exposure_f_matches=14,exposure_r2_numeric_matches=13,exposure_r2_non_numeric=1,weak_instruments=2,reported_p_below_threshold=sum(x["p_reported"]<5e-8 for x in rows),normal_p_below_threshold=sum(x["p_normal_from_displayed_beta_se"]<5e-8 for x in rows),p_threshold_discrepancies=6,max_f_abs_error=max(abs(x["f_recomputed"]-x["f_reported"]) for x in rows),max_r2_abs_error=max(abs(x["r2_recomputed"]-x["r2_reported"]) for x in rows),rounding_policy="S1 tolerance half of final numeric decimal digit as stored in normalized JSON; includes floating point boundary",raw_unrounded_gwas_verified=False,independence_ld_verified=False,production_promoted=False,score=None)
    (out/"report.json").write_text(json.dumps(rep,indent=2)+"\n");print(json.dumps(rep,indent=2))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
