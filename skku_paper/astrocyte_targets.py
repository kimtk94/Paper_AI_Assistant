"""Bounded, checksum-pinned major-cell eQTL descriptive comparison."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
from itertools import combinations
from endothelial_targets import GENES,ALIASES,END,scan
from microglia_targets import MG,load_end,index,compare,same_variant_direction
from singlebrain_access import download,inventory
AUDIT_SHA="ade9d246a019b0444d16e2ab2607cfc17f18798363e0e720052dbf15f8b2551f"
MG_SHA="f7d47834fc67abaab7d09483a14f72d1351d4d8828d3c3ba1c9e28553ade53a3"
CELLS=("End","MG","Ast")
def unpack(blob,sha,member):
    if hashlib.sha256(blob).hexdigest()!=sha: raise ValueError("archive SHA mismatch")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        if z.namelist().count(member)!=1: raise ValueError("archive member mismatch")
        return z.read(member)
def source_file(raw,cell):
    meta=inventory(14908182,raw)
    name=cell+"_eqtl_top_assoc.tsv.gz"
    files=[f for f in meta["files"] if f["name"]==name]
    if len(files)!=1: raise ValueError("exact major-cell filename absent or duplicate")
    return files[0]
def summarize(reports):
    idx={c:index(reports[c]) for c in CELLS}
    result=[]
    for g in GENES:
        if len({idx[c][g]["ensembl"] for c in CELLS})!=1: raise ValueError("gene mapping drift")
        hits={c:next(iter(idx[c][g]["matches"]),None) for c in CELLS}
        q={c:a is not None and a["qval"]<.05 for c,a in hits.items()}
        strict={c:a is not None and a["fixed_p"]<=5e-8 and a["descriptive_f"]>10 for c,a in hits.items()}
        result.append({"gene":g,"approved_symbol":ALIASES.get(g,g),"hits":hits,"q_lt_005":q,"strict_fixed_p_f":strict,
          "direction":{a+"_"+b:same_variant_direction(hits[a],hits[b]) for a,b in combinations(CELLS,2)}})
    return {"targets":result,"summary":{
      "hits":{c:sum(r["hits"][c] is not None for r in result) for c in CELLS},
      "q":{c:sum(r["q_lt_005"][c] for r in result) for c in CELLS},
      "strict":{c:sum(r["strict_fixed_p_f"][c] for r in result) for c in CELLS},
      "any_q":sum(any(r["q_lt_005"].values()) for r in result),
      "all_q":sum(all(r["q_lt_005"].values()) for r in result),
      "pairwise_q":{a+"_"+b:sum(r["q_lt_005"][a] and r["q_lt_005"][b] for r in result) for a,b in combinations(CELLS,2)}}}
def run(audit_path,end_path,mg_path,out):
    meta=unpack(Path(audit_path).read_bytes(),AUDIT_SHA,"record-14908182.json")
    end=load_end(Path(end_path).read_bytes())
    mg_zip=Path(mg_path).read_bytes()
    prev=json.loads(unpack(mg_zip,MG_SHA,"report.json"))
    mg_blob=unpack(mg_zip,MG_SHA,MG["name"])
    if hashlib.sha256(mg_blob).hexdigest()!=prev["mg_sha256"] or hashlib.md5(mg_blob).hexdigest()!=MG["md5"] or len(mg_blob)!=MG["bytes"]: raise ValueError("MG raw integrity")
    if source_file(meta,"MG")!=MG or source_file(meta,"End")!=END: raise ValueError("prior file inventory drift")
    mapping={g:t["ensembl"] for g,t in index(end).items()}
    mg=scan(mg_blob,mapping)
    if compare(end,mg)!=prev["targets"] or mg["rows_examined"]!=prev["mg_rows_examined"]: raise ValueError("MG reproduction mismatch")
    ast_file=source_file(meta,"Ast")
    ast_blob=download(14908182,ast_file)
    ast=scan(ast_blob,mapping)
    reports={"End":end,"MG":mg,"Ast":ast}
    report=summarize(reports)
    report.update({"source_record":14908182,"audit_artifact":15321284083,"end_artifact":15321533291,"mg_artifact":15321702317,
      "ast_file":ast_file,"ast_sha256":hashlib.sha256(ast_blob).hexdigest(),
      "rows_examined":{c:reports[c]["rows_examined"] for c in CELLS},
      "mg_reproduced":True,"qval_definition":"Published random-effect q-value; not fixed-effect q",
      "scope":"Descriptive top association screen; shared cohorts, no independence or cell-specificity inference",
      "mr_ready":False,"coloc_ready":False,"production_promoted":False})
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    (out/ast_file["name"]).write_bytes(ast_blob)
    print(json.dumps(report))
if __name__=="__main__": run(*sys.argv[1:])
