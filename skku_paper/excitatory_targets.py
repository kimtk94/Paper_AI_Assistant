"""Six major cell types: pinned replay and descriptive excitatory screen."""
import hashlib,json,sys
from pathlib import Path
from endothelial_targets import scan
from microglia_targets import load_end,index
from astrocyte_targets import AUDIT_SHA,unpack,source_file
from oligodendrocyte_targets import verify_raw
from opc_targets import CELLS as PRIOR,summarize
from singlebrain_access import download
OPC_SHA="224fbeca93953c0e8cc78cc1f8acc0cd7fe88807bb9ce234f523a0b64797ac07"
CELLS=(*PRIOR,"Ext")
def replay_prior(meta,archive,mapping):
    prev=json.loads(unpack(archive,OPC_SHA,"report.json"))
    if set(prev["source_files"])!=set(PRIOR) or set(prev["raw_sha256"])!=set(PRIOR):
        raise ValueError("prior source set mismatch")
    reports={}; raws={}
    for c in PRIOR:
        f=source_file(meta,c)
        if f!=prev["source_files"][c]: raise ValueError("inventory drift "+c)
        raw=unpack(archive,OPC_SHA,f["name"])
        verify_raw(raw,f,prev["raw_sha256"][c])
        reports[c]=scan(raw,mapping);raws[c]=raw
    d=summarize(reports,PRIOR)
    if d["targets"]!=prev["targets"] or d["summary"]!=prev["summary"] or {c:r["rows_examined"] for c,r in reports.items()}!=prev["rows_examined"]:
        raise ValueError("five-cell replay mismatch")
    return reports,raws
def run(audit_path,end_path,opc_path,out):
    meta=unpack(Path(audit_path).read_bytes(),AUDIT_SHA,"record-14908182.json")
    end=load_end(Path(end_path).read_bytes())
    mapping={g:t["ensembl"] for g,t in index(end).items()}
    reports,raws=replay_prior(meta,Path(opc_path).read_bytes(),mapping)
    if reports["End"]["targets"]!=end["targets"] or reports["End"]["rows_examined"]!=end["rows_examined"]:
        raise ValueError("End baseline mismatch")
    ext_file=source_file(meta,"Ext")
    raw=download(14908182,ext_file)
    reports["Ext"]=scan(raw,mapping);raws["Ext"]=raw
    report=summarize(reports,CELLS)
    report.update({"source_record":14908182,"prior_artifacts":[15321284083,15321533291,15321619540],
      "source_files":{c:source_file(meta,c) for c in CELLS},
      "raw_sha256":{c:hashlib.sha256(raws[c]).hexdigest() for c in CELLS},
      "rows_examined":{c:reports[c]["rows_examined"] for c in CELLS},
      "prior_five_cell_comparison_reproduced":True,
      "qval_definition":"Published random-effect q-value; not fixed-effect q",
      "scope":"Descriptive top association; shared cohorts, no independent replication or cell specificity inference",
      "mr_ready":False,"coloc_ready":False,"production_promoted":False})
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    for c in CELLS: (out/source_file(meta,c)["name"]).write_bytes(raws[c])
    print(json.dumps(report))
if __name__=="__main__": run(*sys.argv[1:])
