"""Preserve original Folate R2 string and calculate separate conditional scenarios."""
import hashlib,io,json,math,sys,zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
def sha(b):return hashlib.sha256(b).hexdigest()
def run(source,original,out):
    assert sha(source.read_bytes())=="be266a0667ac389b12078f6b7be5ae290e7362a10b04699395216796f2564ddf"
    assert sha(original.read_bytes())=="6fe60c268651a63c5ccc1016e21cf7c570042afe5ac366662c05709bd4ac524c"
    with zipfile.ZipFile(original) as z:
        assert z.testzip() is None
        workbook=z.read("12916_2023_3018_MOESM2_ESM.xlsx")
    assert sha(workbook)=="29705babb67f57164e3db3b40bb1f8b61db7a7492434df0326673c0a4c8c8b4d"
    ns={"x":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(workbook)) as z:
        assert z.testzip() is None
        sheet=ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
        strings=ET.fromstring(z.read("xl/sharedStrings.xml"))
        c=sheet.find('.//x:c[@r="J12"]',ns)
        assert c is not None and c.get("t")=="s" and c.find("x:f",ns) is None
        val="".join(t.text or "" for t in strings.findall("x:si",ns)[int(c.findtext("x:v",namespaces=ns))].findall(".//x:t",ns))
        assert val=="Fig"
        assert not any(x.get("ref")=="J12" for x in sheet.findall(".//x:hyperlink",ns))
        assert not any("drawing" in n or "/media/" in n for n in z.namelist())
    with zipfile.ZipFile(source) as z:
        assert z.testzip() is None
        manifest=json.loads(z.read("report.json"))
        def load(n):
            b=z.read(n+".jsonl")
            rows=[json.loads(l) for l in b.splitlines()]
            assert sha(b)==manifest["files"][n]["sha256"] and len(rows)==manifest["files"][n]["rows"]
            return rows
        ex=[r for r in load("exposure_gwas") if r["values"][0]=="Vitamin B9 (folate)"]
        iv=[r for r in load("instruments") if r["exposure"]=="Vitamin B9 (folate)"]
    assert len(ex)==1 and ex[0]["source_row"]==12 and ex[0]["values"][9]==val and len(iv)==2
    # Grarup 2013 Table 2: manually transcribed Icelandic effect/P and combined-stage N/P.
    source_table={"rs1801133":(.096,1e-28,37337,9.5e-53),"rs652197":(.069,2.5e-10,37465,1.4e-12)}
    rows=[]
    for r in iv:
        b,s,p,n,rf,rr=r["values"][4:10]
        sb,sp,cn,cp=source_table[r["rsid"]]
        assert b==sb and p==sp and n==28913
        f=(b/s)**2; r2=f/(f+n)
        assert abs(f-rf)<1e-8 and abs(r2-rr)<1e-12
        rows.append(dict(rsid=r["rsid"],source_row=r["source_row"],beta=b,se=s,p=p,n=n,f=f,r2=r2,source_discovery_beta=sb,source_discovery_p=sp,source_combined_n=cn,source_combined_p=cp,combined_n_only_r2_scenario=f/(f+cn),combined_n_only_is_not_corrected_estimate=True))
    mean=sum(r["f"] for r in rows)/2; total=sum(r["r2"] for r in rows)
    assert round(mean,1)==ex[0]["values"][8] and abs(total-.00564135606013355)<1e-12
    out.mkdir(parents=True,exist_ok=False)
    data="".join(json.dumps(r,sort_keys=True,allow_nan=False)+"\n" for r in rows).encode()
    (out/"folate_r2.jsonl").write_bytes(data)
    report=dict(status="ORIGINAL_NONNUMERIC_R2_CONFIRMED_RECOMPUTED_SEPARATELY",source_cell="Supplementary Table 1!J12",published_r2=val,published_numeric_r2=None,recomputed_sum_r2=total,mean_f=mean,combined_n_only_sum_r2_scenario=sum(r["combined_n_only_r2_scenario"] for r in rows),source_doi="10.1371/journal.pgen.1003530",source_locator="Table 2, Icelandic and combined columns",source_table_extraction="manual; CI checks pinned transcription and arithmetic",author_intent_verified=False,ld_independence_verified=False,raw_gwas_verified=False,score=None,output_sha256=sha(data))
    (out/"report.json").write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report,indent=2))
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
