"""Compare major Microglia and Endothelial top hits; no cross-cell inference."""
import hashlib,io,json,math,re,sys,zipfile
from pathlib import Path
from endothelial_targets import GENES,ALIASES,END,scan
from singlebrain_access import download

MG={"name":"MG_eqtl_top_assoc.tsv.gz","bytes":1593721,"md5":"7d747439f6f34cc705f493518b7a0605"}
END_ARCHIVE_SHA="d0f37f75f14f5b7f6be9ab8c78ff26ca02ceb40ec9a55c3fdce7f81ba5bbce51"
END_ARTIFACT=15321533291

def load_end(blob):
    if hashlib.sha256(blob).hexdigest()!=END_ARCHIVE_SHA:
        raise ValueError("End archive checksum mismatch")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        if z.namelist().count("report.json")!=1: raise ValueError("End report identity")
        d=json.loads(z.read("report.json"))
    if d.get("source_file")!=END or d.get("source_record")!=14908182 or d.get("production_promoted") is not False:
        raise ValueError("End source mismatch")
    return d

def index(report):
    targets=report["targets"]
    if [t["gene"] for t in targets]!=GENES: raise ValueError("target list drift")
    d={}
    for t in targets:
        if t["approved_symbol"]!=ALIASES.get(t["gene"],t["gene"]) or not re.fullmatch(r"ENSG[0-9]{11}",t["ensembl"]):
            raise ValueError("invalid gene mapping")
        hits=t["matches"]
        if len(hits)>1: raise ValueError("ambiguous feature")
        if t["status"]!=("TOP_ASSOC_PRESENT" if hits else "NOT_FOUND_IN_TOP_FILE"): raise ValueError("invalid hit status")
        d[t["gene"]]=t
    if len({t["ensembl"] for t in targets})!=len(GENES): raise ValueError("duplicate gene mapping")
    return d

def same_variant_direction(a,b):
    if a is None or b is None: return "NOT_COMPARABLE_MISSING_HIT"
    if any(a[k]!=b[k] for k in ("feature","variant","chr","pos","ref","alt")):
        return "NOT_COMPARABLE_DIFFERENT_TOP_VARIANT_OR_FEATURE"
    if a["effect_allele"] not in (a["ref"],a["alt"]) or b["effect_allele"] not in (b["ref"],b["alt"]):
        raise ValueError("allele mismatch")
    aligned=b["beta"] if a["effect_allele"]==b["effect_allele"] else -b["beta"]
    product=a["beta"]*aligned
    return "SAME_SIGN" if product>0 else "OPPOSITE_SIGN" if product<0 else "ZERO_EFFECT"

def compare(end,mg):
    e=index(end); m=index(mg); result=[]
    for g in GENES:
        if e[g]["ensembl"]!=m[g]["ensembl"]: raise ValueError("mapping drift")
        a=next(iter(e[g]["matches"]),None); b=next(iter(m[g]["matches"]),None)
        result.append({"gene":g,"approved_symbol":e[g]["approved_symbol"],"ensembl":e[g]["ensembl"],
          "end":a,"mg":b,"end_q_lt_005":a is not None and a["qval"]<.05,"mg_q_lt_005":b is not None and b["qval"]<.05,
          "end_fixed_p_le_5e8":a is not None and a["fixed_p"]<=5e-8,
          "mg_fixed_p_le_5e8":b is not None and b["fixed_p"]<=5e-8,
          "direction":same_variant_direction(a,b)})
    return result

def run(archive,out):
    end=load_end(Path(archive).read_bytes())
    mapping={g:t["ensembl"] for g,t in index(end).items()}
    # Reuse exact source-mapped IDs, rather than querying a moving annotation again.
    mg_blob=download(14908182,MG)
    mg=scan(mg_blob,mapping)
    rows=compare(end,mg)
    report={"source_record":14908182,"end_artifact":END_ARTIFACT,"end_archive_sha256":END_ARCHIVE_SHA,
      "mg_file":MG,"mg_sha256":hashlib.sha256(mg_blob).hexdigest(),"hgnc_sha256":end["hgnc_sha256"],
      "end_rows_examined":end["rows_examined"],"mg_rows_examined":mg["rows_examined"],
      "summary":{"end_hits":sum(r["end"] is not None for r in rows),"mg_hits":sum(r["mg"] is not None for r in rows),
      "end_q":sum(r["end_q_lt_005"] for r in rows),"mg_q":sum(r["mg_q_lt_005"] for r in rows),
      "both_q":sum(r["end_q_lt_005"] and r["mg_q_lt_005"] for r in rows),
      "mg_strict_fixed_p":sum(r["mg_fixed_p_le_5e8"] for r in rows)},
      "targets":rows,"qval_definition":"Random-effect association adjusted for variants and features (Storey q); not fixed-effect q",
      "comparison_scope":"Descriptive top hits only; same sign assessed only for identical feature/variant/coordinates/ref/alt, with effect allele alignment. Shared cohorts; no independent replication or cell-specificity test.",
      "cell_specific_n":"NOT_VERIFIED","mr_ready":False,"coloc_ready":False,"production_promoted":False}
    out=Path(out); out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    (out/MG["name"]).write_bytes(mg_blob)
    print(json.dumps(report))
if __name__=="__main__": run(sys.argv[1],sys.argv[2])
