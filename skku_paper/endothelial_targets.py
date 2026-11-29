"""Read-only descriptive top-eQTL screen. No MR or colocalization."""
import csv,gzip,hashlib,io,json,math,re,sys,urllib.request
from pathlib import Path
from singlebrain_access import download
GENES="ABO ALDH2 CD40 F11 FGF5 FURIN GRK5 IL6RA KIAA0319 MMP12 PROCR SCARA5 SWAP70 TFPI TMPRSS5".split()
ALIASES={"IL6RA":"IL6R"} # NCBI Gene 3570 / HGNC:6019
APPROVED_TO_INPUT={ALIASES.get(s,s):s for s in GENES}
END={"name":"End_eqtl_top_assoc.tsv.gz","bytes":1846860,"md5":"a53d33430325d0dc11d38e0ee89b1612"}
HGNC="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
def read_hgnc():
    req=urllib.request.Request(HGNC,headers={"User-Agent":"SKKU-Paper-target-screen/1.0"})
    with urllib.request.urlopen(req,timeout=60) as r:
        data=r.read(25*1024*1024+1)
    if len(data)>25*1024*1024: raise ValueError("HGNC size cap")
    return data
def map_genes(data):
    out={}
    for r in csv.DictReader(io.StringIO(data.decode("utf-8-sig")),delimiter="\t"):
        if r.get("symbol") in APPROVED_TO_INPUT and r.get("status")=="Approved":
            symbol=APPROVED_TO_INPUT[r["symbol"]]; ens=r["ensembl_gene_id"]
            if symbol=="IL6RA" and ens!="ENSG00000160712": raise ValueError("IL6R reference mismatch")
            if symbol in out or not re.fullmatch(r"ENSG[0-9]{11}",ens): raise ValueError("ambiguous HGNC mapping "+symbol)
            out[symbol]=ens
    if set(out)!=set(GENES) or len(set(out.values()))!=len(GENES): raise ValueError("incomplete HGNC mapping; missing="+",".join(sorted(set(GENES)-set(out))))
    return out
def map_rest(out):
    from urllib.parse import quote
    import time
    mapping={}
    for symbol in GENES:
        url="https://rest.genenames.org/fetch/symbol/"+quote(ALIASES.get(symbol,symbol),safe="")
        req=urllib.request.Request(url,headers={"Accept":"application/json","User-Agent":"SKKU-Paper-target-screen/1.0"})
        with urllib.request.urlopen(req,timeout=30) as r:
            raw=r.read(1024*1024+1)
        if len(raw)>1024*1024: raise ValueError("HGNC REST cap")
        (out/(symbol+".json")).write_bytes(raw)
        docs=json.loads(raw)["response"]["docs"]
        if len(docs)!=1: raise ValueError("ambiguous REST match "+symbol)
        d=docs[0]; ens=d.get("ensembl_gene_id","")
        if d.get("symbol")!=ALIASES.get(symbol,symbol) or d.get("status")!="Approved" or not re.fullmatch(r"ENSG[0-9]{11}",ens): raise ValueError("invalid REST match "+symbol)
        if symbol=="IL6RA" and ens!="ENSG00000160712": raise ValueError("IL6R reference mismatch")
        mapping[symbol]=ens
        time.sleep(0.25)
    if len(set(mapping.values()))!=len(GENES): raise ValueError("duplicate REST mapping")
    return mapping
def scan(blob,mapping):
    hits={s:[] for s in GENES}
    inverse={v:k for k,v in mapping.items()}
    rows=0
    with gzip.open(io.BytesIO(blob),"rt",encoding="utf8",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        required={"feature","variant_id","chr","pos","ref","alt","Allele","fixed_beta","fixed_sd","Fixed_P","Random_P","qval"}
        if not required.issubset(reader.fieldnames or []): raise ValueError("schema mismatch")
        for r in reader:
            rows+=1
            if rows>200000 or None in r: raise ValueError("unexpected rows")
            feature=r["feature"]
            base=re.sub(r"\.[0-9]+$","",feature)
            symbol=inverse.get(base)
            if not symbol: continue
            beta,se,p,q,rp=map(float,(r["fixed_beta"],r["fixed_sd"],r["Fixed_P"],r["qval"],r["Random_P"]))
            if not all(math.isfinite(x) for x in (beta,se,p,q,rp)) or se<=0 or not all(0<=x<=1 for x in (p,q,rp)): raise ValueError("invalid target statistic")
            if r["Allele"] not in (r["ref"],r["alt"]): raise ValueError("effect allele mismatch")
            hits[symbol].append({"feature":feature,"variant":r["variant_id"],"chr":r["chr"],"pos":int(r["pos"]),"ref":r["ref"],"alt":r["alt"],"effect_allele":r["Allele"],"beta":beta,"se":se,"fixed_p":p,"random_p":rp,"qval":q,"descriptive_f":(beta/se)**2})
    if rows==0: raise ValueError("empty file")
    return {"rows_examined":rows,"targets":[{"gene":s,"approved_symbol":ALIASES.get(s,s),"ensembl":mapping[s],"status":"TOP_ASSOC_PRESENT" if hits[s] else "NOT_FOUND_IN_TOP_FILE","matches":hits[s]} for s in GENES]}
def run(out):
    out.mkdir(exist_ok=False,parents=True)
    hgnc=read_hgnc()
    try:
        mapping=map_genes(hgnc)
        mapping_source="HGNC_TSV"
    except ValueError as e:
        print("HGNC TSV mapping gate:",e,flush=True)
        mapping=map_rest(out)
        mapping_source="HGNC_EXACT_SYMBOL_REST"
    blob=download(14908182,END)
    report=scan(blob,mapping)
    report.update({"source_file":END,"hgnc_sha256":hashlib.sha256(hgnc).hexdigest(),"hgnc_source":HGNC,"mapping_source":mapping_source,"alias_evidence":{"IL6RA":{"approved_symbol":"IL6R","ensembl":"ENSG00000160712","source":"https://www.ncbi.nlm.nih.gov/gene/3570"}},"source_record":14908182,"genome_build":"GRCh38 per record dictionary","effect_allele_definition":"Allele column per record dictionary","cohort_observations":983,"unique_donors":757,"endothelial_specific_n":"NOT_VERIFIED","mr_ready":False,"coloc_ready":False,"production_promoted":False})
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    print(json.dumps(report))
if __name__=="__main__": run(Path(sys.argv[1]))
