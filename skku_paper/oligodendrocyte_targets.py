"""Four-major-cell descriptive screen; pinned sources and exact prior replay."""
import hashlib,json,sys
from pathlib import Path
from itertools import combinations
from endothelial_targets import GENES,ALIASES,END,scan
from microglia_targets import MG,load_end,index,same_variant_direction,compare
from astrocyte_targets import AUDIT_SHA,MG_SHA,unpack,source_file,summarize as prior_summary
from singlebrain_access import download
AST_SHA="f3926a8870185c602cd84f9936264bbcbef05d32a0cac6f80b2c0d29a51bde3b"
CELLS=("End","MG","Ast","OD")
def summarize(reports):
    if set(reports)!=set(CELLS): raise ValueError("cell set mismatch")
    idx={c:index(reports[c]) for c in CELLS}
    result=[]
    for g in GENES:
        if len({idx[c][g]["ensembl"] for c in CELLS})!=1: raise ValueError("gene mapping drift")
        hits={c:next(iter(idx[c][g]["matches"]),None) for c in CELLS}
        q={c:a is not None and a["qval"]<.05 for c,a in hits.items()}
        strict={c:a is not None and a["fixed_p"]<=5e-8 and a["descriptive_f"]>10 for c,a in hits.items()}
        result.append({"gene":g,"approved_symbol":ALIASES.get(g,g),"hits":hits,"q_lt_005":q,"strict_fixed_p_f":strict,
          "direction":{a+"_"+b:same_variant_direction(hits[a],hits[b]) for a,b in combinations(CELLS,2)}})
    return {"targets":result,"summary":{"hits":{c:sum(r["hits"][c] is not None for r in result) for c in CELLS},
      "q":{c:sum(r["q_lt_005"][c] for r in result) for c in CELLS},
      "strict":{c:sum(r["strict_fixed_p_f"][c] for r in result) for c in CELLS},
      "any_q":sum(any(r["q_lt_005"].values()) for r in result),
      "all_q":sum(all(r["q_lt_005"].values()) for r in result),
      "unique_strict":sum(any(r["strict_fixed_p_f"].values()) for r in result),
      "pairwise_q":{a+"_"+b:sum(r["q_lt_005"][a] and r["q_lt_005"][b] for r in result) for a,b in combinations(CELLS,2)}}}
def verify_raw(blob,f,sha):
    if len(blob)!=f["bytes"] or hashlib.md5(blob).hexdigest()!=f["md5"] or hashlib.sha256(blob).hexdigest()!=sha:
        raise ValueError("raw file checksum mismatch")
def run(audit_path,end_path,mg_path,ast_path,out):
    meta=unpack(Path(audit_path).read_bytes(),AUDIT_SHA,"record-14908182.json")
    end=load_end(Path(end_path).read_bytes())
    mapping={g:t["ensembl"] for g,t in index(end).items()}
    if source_file(meta,"End")!=END or source_file(meta,"MG")!=MG: raise ValueError("prior inventory mismatch")
    mg_zip=Path(mg_path).read_bytes();prev_mg=json.loads(unpack(mg_zip,MG_SHA,"report.json"))
    mg_raw=unpack(mg_zip,MG_SHA,MG["name"]);verify_raw(mg_raw,MG,prev_mg["mg_sha256"])
    mg=scan(mg_raw,mapping)
    if compare(end,mg)!=prev_mg["targets"] or mg["rows_examined"]!=prev_mg["mg_rows_examined"]: raise ValueError("MG replay mismatch")
    ast_zip=Path(ast_path).read_bytes();prev_ast=json.loads(unpack(ast_zip,AST_SHA,"report.json"))
    ast_file=source_file(meta,"Ast")
    if ast_file!=prev_ast["ast_file"]: raise ValueError("Ast inventory mismatch")
    ast_raw=unpack(ast_zip,AST_SHA,ast_file["name"]);verify_raw(ast_raw,ast_file,prev_ast["ast_sha256"])
    ast=scan(ast_raw,mapping)
    prior={"End":end,"MG":mg,"Ast":ast}
    replay=prior_summary(prior)
    if replay["targets"]!=prev_ast["targets"] or replay["summary"]!=prev_ast["summary"] or {c:r["rows_examined"] for c,r in prior.items()}!=prev_ast["rows_examined"]:
        raise ValueError("three-cell replay mismatch")
    od_file=source_file(meta,"OD")
    od_raw=download(14908182,od_file);od=scan(od_raw,mapping)
    reports={**prior,"OD":od}
    report=summarize(reports)
    report.update({"source_record":14908182,"prior_artifacts":[15321284083,15321533291,15321702317,15322335103],
      "od_file":od_file,"od_sha256":hashlib.sha256(od_raw).hexdigest(),
      "rows_examined":{c:reports[c]["rows_examined"] for c in CELLS},
      "prior_three_cell_comparison_reproduced":True,"end_raw_replayed":False,
      "qval_definition":"Published random-effect q-value; not fixed-effect q",
      "scope":"Descriptive top association; shared cohorts, no independence or cell-specificity inference",
      "mr_ready":False,"coloc_ready":False,"production_promoted":False})
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    (out/od_file["name"]).write_bytes(od_raw)
    print(json.dumps(report))
if __name__=="__main__": run(*sys.argv[1:])
