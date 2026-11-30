"""Pinned Supplement row audit; no independent MR re-estimation."""
import hashlib, io, json, math, re, sys, zipfile
from collections import Counter
from pathlib import Path
import openpyxl

ARCHIVE_SHA="6fe60c268651a63c5ccc1016e21cf7c570042afe5ac366662c05709bd4ac524c"
WORKBOOK_SHA="29705babb67f57164e3db3b40bb1f8b61db7a7492434df0326673c0a4c8c8b4d"
XLSX="12916_2023_3018_MOESM2_ESM.xlsx"
PRIMARY="Combined UK Biobank and FinnGen cohort"
ALIASES={"Blood magnesium":"Magnesium","Toenail and blood selenium":"Selenium","Vitamin B9 (folic acid)":"Vitamin B9 (folate)","25-OH vitamin D":"Vitamin D (25-hydroxyvitamin D)","Vitamin E (alpha-tocopherol)":"Vitamin E"}
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def num(x): return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)
def canonical(x): return ALIASES.get(x,x)
def dump(out,name,rows):
    p=out/(name+".jsonl")
    p.write_text("".join(json.dumps(x,ensure_ascii=False,allow_nan=False)+"\n" for x in rows),encoding="utf-8")
    return dict(rows=len(rows),sha256=sha(p.read_bytes()))
def audit(archive,out):
    raw=archive.read_bytes()
    require(sha(raw)==ARCHIVE_SHA,"archive SHA")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,"archive CRC")
        b=z.read(XLSX)
    require(sha(b)==WORKBOOK_SHA,"workbook SHA")
    with zipfile.ZipFile(io.BytesIO(b)) as z: require(z.testzip() is None,"workbook CRC")
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    s1,s2,s3,s4=[list(w[f"Supplementary Table {n}"].values) for n in range(1,5)]
    w.close()
    def record(table,row,values):
        return dict(source_table=table,source_row=row,source_sha256=WORKBOOK_SHA,values=list(values))
    exposure=[record("S1",i,r[:10]) for i,r in enumerate(s1,1) if 3<=i<=16]
    confounder=[record("S1",i,r[:10]) for i,r in enumerate(s1,1) if 18<=i<=21]
    require(len(exposure)==14 and len(confounder)==4,"S1 counts")
    counts={r[0]:r[7] for r in s1[2:16]}
    ivs=[]; associations=[]; outcome_counts=Counter(); cohort=None; missing=0
    for i,r in enumerate(s2[3:],4):
        require(re.fullmatch(r"rs\d+",r[1]) is not None,"rsID")
        require(r[2] in "ACGT" and r[3] in "ACGT" and r[2]!=r[3],"alleles")
        require(all(num(x) for x in r[4:10]) and r[5]>0 and 0<r[6]<=1,"IV numeric")
        ivs.append(dict(record("S2",i,r[:10]),exposure=canonical(r[0]),rsid=r[1]))
    keys={(x["exposure"],x["rsid"]) for x in ivs}
    require(len(ivs)==len(keys)==55 and Counter(x["exposure"] for x in ivs)==counts,"S1/S2 counts")
    for j in range(10,154,3):
        if s2[0][j]:
            cohort={"UK Biobank plus FinnGen":PRIMARY,"Cancer consortia":"Cancer consortia"}[s2[0][j]]
        for i,r in enumerate(s2[3:],4):
            t=r[j:j+3]
            k=(canonical(r[0]),s2[1][j],cohort)
            available=all(num(x) for x in t)
            require(available or all(x=="NA" for x in t),"partial outcome triple")
            if available:
                require(t[1]>0 and 0<=t[2]<=1,"outcome numeric")
                outcome_counts[k]+=1
            else: missing+=1
            associations.append(dict(record("S2",i,t),source_column=j+1,exposure=k[0],outcome=k[1],cohort=k[2],rsid=r[1],available=available))
    results=[]; result_keys=set(); censored=[]; nominal=0
    for i,r in enumerate(s3[2:],3):
        k=tuple(r[:3]); require(k not in result_keys,"duplicate MR key");result_keys.add(k)
        require(r[6]==outcome_counts[k],"NSNP S2/S3 mismatch")
        require(0<r[4]<=r[5] and r[3]>0,"sample count")
        m=re.fullmatch(r"([\d.]+) \(([\d.]+) to ([\d.]+)\)",r[11])
        require(m is not None,"OR format")
        est,lo,hi=map(float,m.groups());require(0<lo<=est<=hi,"OR CI order")
        p=r[12];require((num(p) and 0<=p<=1) or p=="<0.001","P format")
        if isinstance(p,str): censored.append(dict(source_row=i,exposure=k[0],outcome=k[1],cohort=k[2],raw=p,upper_bound=0.001))
        if k[2]==PRIMARY and (p=="<0.001" or p<0.05): nominal+=1
        results.append(dict(record("S3",i,r),exposure=k[0],outcome=k[1],cohort=k[2],ivw_or=est,ci_lower=lo,ci_upper=hi,p_exact=p if num(p) else None,p_upper_bound=0.001 if isinstance(p,str) else None))
    require(len(result_keys)==672 and Counter(x["cohort"] for x in results)=={PRIMARY:308,"Cancer consortia":364},"MR families")
    require(set(outcome_counts)==result_keys,"association key coverage")
    require(len(associations)==2640 and missing==67 and sum(outcome_counts.values())==2573,"association count")
    iv_index={(x["exposure"],x["rsid"]):x for x in ivs}
    conf=[];differences=[]
    for i,r in enumerate(s4[2:],3):
        k=(canonical(r[0]),r[1]); x=iv_index[k]["values"]
        require(tuple(x[2:4])==r[2:4] and x[6]==r[6],"S2/S4 identity or p mismatch")
        if tuple(x[4:6])!=r[4:6]:
            differences.append(dict(exposure=k[0],rsid=k[1],s2_beta_se=x[4:6],s4_beta_se=list(r[4:6]),status="UNIT_NOT_VERIFIED"))
        conf.append(dict(record("S4",i,r),exposure=k[0],rsid=k[1]))
    require(len(conf)==55 and {(x["exposure"],x["rsid"]) for x in conf}==keys,"S4 keys")
    weak=[dict(exposure=x["exposure"],rsid=x["rsid"],reported_f=x["values"][8]) for x in ivs if x["values"][8]<10]
    require(len(weak)==2 and len(differences)==10 and len(censored)==6 and nominal==18,"QC regression")
    b12=next(x for x in results if (x["exposure"],x["outcome"],x["cohort"])==("Vitamin B12","Colorectal cancer",PRIMARY))
    require(b12["source_row"]==83 and b12["ci_upper"]==1.345,"B12 provenance")
    out.mkdir(parents=True,exist_ok=False)
    files={}
    for name,rows in [("exposure_gwas",exposure),("confounder_gwas",confounder),("instruments",ivs),("snp_outcome_associations",associations),("mr_results",results),("instrument_confounders",conf),("unit_discrepancies",differences),("weak_instruments",weak),("censored_pvalues",censored)]:
        files[name]=dump(out,name,rows)
    report=dict(status="PUBLISHED_SUPPLEMENT_ROW_AUDIT_PASS",pmid="37605270",archive_sha256=ARCHIVE_SHA,workbook_sha256=WORKBOOK_SHA,files=files,nsnp_matches=672,available_snp_outcome_triples=2573,missing_snp_outcome_triples=67,primary_nominal_significant=nominal,exact_bonferroni_status="CENSORED_P_VALUES_NOT_RESOLVED",b12_supplement_ci_upper=1.345,b12_main_text_ci_upper=1.365,official_correction_verified=False,clumping_units_verified=False,full_gwas_access_verified=False,independent_mr_reproduced=False,production_promoted=False)
    (out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    audit(Path(sys.argv[1]),Path(sys.argv[2]))
