"""Five major cell types: exact source replay and descriptive OPC screening."""
import hashlib,json,sys
from pathlib import Path
from itertools import combinations
from endothelial_targets import GENES,ALIASES,END,scan
from microglia_targets import MG,load_end,index,same_variant_direction
from astrocyte_targets import AUDIT_SHA,MG_SHA,unpack,source_file
from oligodendrocyte_targets import AST_SHA,verify_raw,summarize as prior_summary
from singlebrain_access import download
OD_SHA="b7659d92fa9749d91137bdb18a4bda3debe61b8bcd4e21e9d3b0059b63c35a81"
CELLS=("End","MG","Ast","OD","OPC")
def summarize(reports,cells=CELLS):
    if set(reports)!=set(cells): raise ValueError("cell set mismatch")
    idx={c:index(reports[c]) for c in cells}
    result=[]
    for g in GENES:
        if len({idx[c][g]["ensembl"] for c in cells})!=1: raise ValueError("gene mapping drift")
        hits={c:next(iter(idx[c][g]["matches"]),None) for c in cells}
        q={c:a is not None and a["qval"]<.05 for c,a in hits.items()}
        strict={c:a is not None and a["fixed_p"]<=5e-8 and a["descriptive_f"]>10 for c,a in hits.items()}
        result.append({"gene":g,"approved_symbol":ALIASES.get(g,g),"hits":hits,"q_lt_005":q,"strict_fixed_p_f":strict,
          "direction":{a+"_"+b:same_variant_direction(hits[a],hits[b]) for a,b in combinations(cells,2)}})
    return {"targets":result,"summary":{
      "hits":{c:sum(r["hits"][c] is not None for r in result) for c in cells},
      "q":{c:sum(r["q_lt_005"][c] for r in result) for c in cells},
      "strict":{c:sum(r["strict_fixed_p_f"][c] for r in result) for c in cells},
      "any_q":sum(any(r["q_lt_005"].values()) for r in result),
      "all_q":sum(all(r["q_lt_005"].values()) for r in result),
      "unique_strict":sum(any(r["strict_fixed_p_f"].values()) for r in result),
      "pairwise_q":{a+"_"+b:sum(r["q_lt_005"][a] and r["q_lt_005"][b] for r in result) for a,b in combinations(cells,2)}}}
def run(audit_path,end_path,mg_path,ast_path,od_path,out):
    meta=unpack(Path(audit_path).read_bytes(),AUDIT_SHA,"record-14908182.json")
    prev_end=load_end(Path(end_path).read_bytes())
    mapping={g:t["ensembl"] for g,t in index(prev_end).items()}
    if source_file(meta,"End")!=END or source_file(meta,"MG")!=MG: raise ValueError("prior inventory mismatch")
    raw_end=download(14908182,END);end=scan(raw_end,mapping)
    if end["targets"]!=prev_end["targets"] or end["rows_examined"]!=prev_end["rows_examined"]: raise ValueError("End replay mismatch")
    reports={"End":end}; raws={"End":raw_end}
    prev_od=None
    for c,p,sha in (("MG",mg_path,MG_SHA),("Ast",ast_path,AST_SHA),("OD",od_path,OD_SHA)):
        z=Path(p).read_bytes();d=json.loads(unpack(z,sha,"report.json"))
        f=source_file(meta,c)
        if f!=d[c.lower()+"_file"]: raise ValueError(c+" inventory mismatch")
        raw=unpack(z,sha,f["name"]);verify_raw(raw,f,d[c.lower()+"_sha256"])
        reports[c]=scan(raw,mapping);raws[c]=raw
        if c=="OD": prev_od=d
    replay=prior_summary(reports)
    if replay["targets"]!=prev_od["targets"] or replay["summary"]!=prev_od["summary"] or {c:r["rows_examined"] for c,r in reports.items()}!=prev_od["rows_examined"]:
        raise ValueError("four-cell replay mismatch")
    opc_file=source_file(meta,"OPC");opc_raw=download(14908182,opc_file)
    reports["OPC"]=scan(opc_raw,mapping);raws["OPC"]=opc_raw
    report=summarize(reports)
    report.update({"source_record":14908182,"prior_artifacts":[15321284083,15321533291,15321702317,15322335103,15321364192],
      "source_files":{c:source_file(meta,c) for c in CELLS},"raw_sha256":{c:hashlib.sha256(raws[c]).hexdigest() for c in CELLS},
      "rows_examined":{c:reports[c]["rows_examined"] for c in CELLS},
      "prior_four_cell_comparison_reproduced":True,"end_raw_replayed":True,
      "qval_definition":"Published random-effect q-value; not fixed-effect q",
      "scope":"Descriptive top association screen; shared cohorts, no independence or cell-specificity inference",
      "mr_ready":False,"coloc_ready":False,"production_promoted":False})
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    for c in CELLS: (out/source_file(meta,c)["name"]).write_bytes(raws[c])
    print(json.dumps(report))
if __name__=="__main__": run(*sys.argv[1:])
