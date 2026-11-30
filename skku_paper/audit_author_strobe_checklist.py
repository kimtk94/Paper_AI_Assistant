"""Verify the author checklist and compare locator-level reporting, without scoring."""
import collections, hashlib, io, json, re, sys, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
SHA="d3a4612a5f570f235e09a7532d002f0b112d989f5152b2830ac05920bdcc8ac7"
DOCX="2d0093ba9af37841082a21e4379868dea3b5bad70d9699336ab946acb4c65a16"
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main","m":"http://schemas.openxmlformats.org/officeDocument/2006/math"}
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def run(source,out):
    raw=source.read_bytes();require(sha(raw)==SHA,"archive hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,"archive CRC")
        d=json.loads(z.read("review.json"));report=json.loads(z.read("report.json"));b=z.read("author_supplement.docx")
    require(sha(b)==DOCX==report["author_checklist_sha256"],"DOCX hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(z.testzip() is None,"DOCX CRC");root=ET.fromstring(z.read("word/document.xml"))
    tables=root.findall(".//w:tbl",NS);require(len(tables)==1,"table count")
    rows=tables[0].findall("w:tr",NS);require(len(rows)==48,"row count")
    loc={}
    for i,r in enumerate(rows,1):
        c=[" ".join(x.text or "" for x in cell.findall(".//w:t",NS)) for cell in r.findall("w:tc",NS)]
        m=re.match(r"^(\d+)\.",c[0]) if c else None
        if m:
            k=int(m.group(1));require(k not in loc and len(c)>1 and c[1].strip(),"locator")
            loc[k]=(i,bool(re.search("not applicable|not relevant",c[1],re.I)))
    require(set(loc)==set(range(1,21)),"item coverage")
    na=[k for k,v in loc.items() if v[1]];require(na==[4,6,9,10,11,13],"N/A main item groups")
    para=root.findall("w:body/w:p",NS)
    text="\n".join("".join(x.text or "" for x in p.findall(".//w:t",NS)) for p in para)
    figures=sorted(set(map(int,re.findall(r"Supplementary Figure (\d+)\.",text))))
    require(figures==list(range(1,56)),"figure headings")
    math=[m for p in para for m in p.findall(".//m:oMath",NS)]
    require(len(math)==2 and "average of SNP-specific F-statistics" in text,"supplementary methods")
    notes={4:"Ethics marked not relevant; verify original GWAS consent and ethics lineage.",6:"Missing data marked not applicable; prior S2 audit found 67 unavailable SNP-outcome triples. Require explicit handling explanation.",9:"Preregistration marked not applicable; distinguish not preregistered from unknown. Historical package settings remain unknown.",10:"Source meta-analysis heterogeneity marked not applicable; verify original GWAS reports.",11:"Absolute risk marked not applicable; this may be reasonable for lifelong genetic exposure; figure locator ends at 51 although headings extend to 55.",13:"Additional sensitivity subitems marked not applicable; distinguish not performed from not relevant; figures not visually assessed."}
    items=[dict(id=x["id"],author_table_row=loc[x["id"]][0],author_locator_present=True,author_na_subitem_group=loc[x["id"]][1],review_status=x["status"],followup=notes.get(x["id"])) for x in d["items"]]
    counts=collections.Counter(x["review_status"] for x in items);require(counts=={"REPORTED":9,"PARTIAL":11},"review boundaries")
    out.mkdir(parents=True,exist_ok=False)
    result=dict(status="AUTHOR_CHECKLIST_LOCATOR_AUDIT_PASS",pmid=d["pmid"],source_archive_sha256=SHA,docx_sha256=DOCX,table_rows=len(rows),items=items,counts=dict(counts),na_item_groups=na,figure_heading_count=len(figures),figure_content_reviewed=False,supplementary_equations_count=len(math),f_aggregation="mean of SNP-specific squared beta/SE ratios",r2_formula_numerically_verified=False,subitem_compliance_complete=False,score=None,independent_gwas_reproduced=False,production_promoted=False)
    (out/"report.json").write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result,indent=2))
if __name__=="__main__":run(Path(sys.argv[1]),Path(sys.argv[2]))
