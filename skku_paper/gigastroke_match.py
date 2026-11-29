"""Bounded indexed GWAS lookup; no MR, no causal claim, no whole-genome download."""
import csv,hashlib,io,json,math,re,sys,urllib.request,zipfile
from pathlib import Path
from urllib.parse import urljoin,urlparse
from html.parser import HTMLParser
from inhibitory_targets import candidate_rows
SHA="cf874afbca54028a71df9d01493ff3e41c28318360c7c3638c6dabc5279df1b2"
ACC="GCST90104540"
BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90104001-GCST90105000/"+ACC+"/harmonised/"
def load_candidates(blob):
    if hashlib.sha256(blob).hexdigest()!=SHA: raise ValueError("candidate artifact SHA mismatch")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        report=json.loads(z.read("report.json"))
        tsv=list(csv.DictReader(io.StringIO(z.read("mr_screen_candidates.tsv").decode()),delimiter="\t"))
    expected=candidate_rows(report)
    if len(expected)!=15 or len(tsv)!=15 or any({k:str(v) for k,v in a.items()}!=b for a,b in zip(expected,tsv)):
        raise ValueError("candidate export mismatch")
    if report["mr_ready"] or report["production_promoted"]: raise ValueError("unexpected promotion")
    return expected
def get(url,max_bytes=2*1024*1024):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"SKKU-Paper-GWAS-audit/1.0"}),timeout=40) as r:
        if urlparse(r.geturl()).hostname!="ftp.ebi.ac.uk": raise ValueError("unexpected source redirect")
        b=r.read(max_bytes+1)
    if len(b)>max_bytes: raise ValueError("metadata cap")
    return b
class Links(HTMLParser):
    def __init__(self): super().__init__();self.names=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            h=dict(attrs).get("href","")
            if re.fullmatch(r"[A-Za-z0-9_.-]+",h): self.names.append(h)
def discover(raw):
    p=Links();p.feed(raw.decode())
    files=sorted({n for n in p.names if ACC in n and n.endswith(".h.tsv.gz")})
    if len(files)!=1: raise ValueError("expected unique harmonised file: "+str(files))
    f=files[0]
    if f+".tbi" not in p.names: raise ValueError("tabix index absent")
    metas=[n for n in p.names if n in (f+"-meta.yaml",f+".yaml",f+"-meta.yml")]
    if len(set(metas))!=1: raise ValueError("metadata missing/ambiguous")
    return f,metas[0]
def validate_meta(raw,filename):
    import yaml
    d=yaml.safe_load(raw)
    build=str(d.get("genome_assembly",d.get("genome_build",""))).upper()
    if not re.fullmatch(r"(GRCH38(?:\.P\d+)?|HG38)",build): raise ValueError("harmonised build unverified: "+build)
    if d.get("is_harmonised") is not True: raise ValueError("harmonised flag unverified")
    if d.get("data_file_name")!=filename: raise ValueError("metadata filename mismatch")
    return d
def read_first_header(url):
    import gzip
    req=urllib.request.Request(url,headers={"Range":"bytes=0-65535","User-Agent":"SKKU-Paper-GWAS-audit/1.0"})
    with urllib.request.urlopen(req,timeout=40) as r:
        if r.status!=206 or urlparse(r.geturl()).hostname!="ftp.ebi.ac.uk" or not r.headers.get("Content-Range","").startswith("bytes 0-"):
            raise ValueError("source did not honor bounded range")
        b=r.read(65537)
    if len(b)>65536: raise ValueError("range cap exceeded")
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as g:
        line=g.readline(16384)
    if not line.endswith(b"\n"): raise ValueError("incomplete header")
    return line.decode("utf8").rstrip("\r\n")
def columns(header):
    cols=header.lstrip("#").split("\t")
    aliases={"chr":["hm_chrom","chromosome"],"pos":["hm_pos","base_pair_location"],"rsid":["hm_rsid","rsid","rs_id"],"ea":["hm_effect_allele","effect_allele"],"oa":["hm_other_allele","other_allele"],"beta":["hm_beta","beta"],"se":["standard_error"],"p":["p_value"],"eaf":["hm_effect_allele_frequency","effect_allele_frequency"]}
    result={}
    for k,opts in aliases.items():
        found=next((c for c in opts if c in cols),None)
        if found is None and k not in ("rsid","eaf"): raise ValueError("missing column "+k)
        result[k]=cols.index(found) if found is not None else None
    return result
def select(candidate,rows,cols):
    def v(row,k):
        return row[cols[k]] if cols[k] is not None else ""
    matching=[]
    for row in rows:
        if v(row,"chr").removeprefix("chr")!=str(candidate["chr"]).removeprefix("chr") or int(v(row,"pos"))!=int(candidate["pos"]): continue
        if {v(row,"ea").upper(),v(row,"oa").upper()}!={candidate["ref"],candidate["alt"]}: continue
        rs=v(row,"rsid")
        if rs not in ("",".","NA",candidate["variant"]): continue
        matching.append(row)
    if not matching: return {"status":"NO_EXACT_MATCH","rows_at_position":len(rows)}
    if len(matching)!=1: return {"status":"AMBIGUOUS_MATCH","rows_at_position":len(rows)}
    r=matching[0];ea=v(r,"ea").upper();oa=v(r,"oa").upper()
    b,se,p=map(float,(v(r,"beta"),v(r,"se"),v(r,"p")))
    if not all(math.isfinite(x) for x in (b,se,p)) or se<=0 or not 0<=p<=1: raise ValueError("invalid outcome statistics")
    pal={ea,oa} in ({"A","T"},{"C","G"})
    return {"status":"PALINDROMIC_HOLD" if pal else "ALLELE_MATCHED_SCREEN_ONLY","rsid":v(r,"rsid"),"outcome_ea":ea,"outcome_oa":oa,"outcome_beta_raw":b,"outcome_se":se,"outcome_p":p,"outcome_eaf":v(r,"eaf"),"outcome_beta_aligned":None if pal else (b if ea==candidate["effect_allele"] else -b),"match_basis":"coordinate_alleles_and_rsid" if v(r,"rsid")==candidate["variant"] else "coordinate_alleles_only"}
def run(archive,out):
    import pysam
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"accession":ACC,"mr_ready":False,"coloc_ready":False,"production_promoted":False,"status":"HOLD","targets":[]}
    try:
        cand=load_candidates(Path(archive).read_bytes())
        raw=get(BASE);(out/"directory.html").write_bytes(raw)
        filename,m=discover(raw);metadata=get(BASE+m);(out/"metadata.yaml").write_bytes(metadata)
        validate_meta(metadata,filename)
        report.update({"source":BASE+filename,"metadata_sha256":hashlib.sha256(metadata).hexdigest(),"build":"GRCh38","source_scope":"indexed regions only; full file checksum not verified"})
        with pysam.TabixFile(BASE+filename,index=BASE+filename+".tbi") as tb:
            header=list(tb.header)
            line=header[-1] if header else read_first_header(BASE+filename)
            cols=columns(line)
            report["header"]=line
            report["header_source"]="tabix" if header else "bounded BGZF range"
            for c in cand:
                chrom=str(c["chr"]).removeprefix("chr")
                contig=next((x for x in (chrom,"chr"+chrom) if x in tb.contigs),None)
                if contig is None: raise ValueError("contig absent "+chrom)
                rows=[r.split("\t") for r in tb.fetch(contig,int(c["pos"])-1,int(c["pos"]))]
                report["targets"].append({"candidate":c,"match":select(c,rows,cols),"raw_rows":rows})
        report["status"]="LOOKUP_COMPLETE_SCREEN_ONLY"
    except Exception as e:
        report["error"]=type(e).__name__+": "+str(e)[:500]
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    print(json.dumps(report))
    return report["status"]=="LOOKUP_COMPLETE_SCREEN_ONLY"
if __name__=="__main__": sys.exit(0 if run(*sys.argv[1:]) else 1)
