"""Seven major cell types: checksum-pinned replay and final descriptive screen."""
import hashlib,json,sys,csv
from pathlib import Path
from endothelial_targets import scan
from microglia_targets import load_end,index
from astrocyte_targets import AUDIT_SHA,unpack,source_file
from oligodendrocyte_targets import verify_raw
from excitatory_targets import CELLS as PRIOR
from opc_targets import summarize
from singlebrain_access import download
EXT_SHA="6bd3c07e99528b09e018fb600cc2f2514695bf836bfec8c263e40270853efcd8"
CELLS=(*PRIOR,"Inh")
def replay_prior(meta,archive,mapping):
    prev=json.loads(unpack(archive,EXT_SHA,"report.json"))
    if set(prev["source_files"])!=set(PRIOR) or set(prev["raw_sha256"])!=set(PRIOR):
        raise ValueError("prior source set mismatch")
    reports={};raws={}
    for c in PRIOR:
        f=source_file(meta,c)
        if f!=prev["source_files"][c]: raise ValueError("inventory drift "+c)
        raw=unpack(archive,EXT_SHA,f["name"])
        verify_raw(raw,f,prev["raw_sha256"][c])
        reports[c]=scan(raw,mapping);raws[c]=raw
    d=summarize(reports,PRIOR)
    if d["targets"]!=prev["targets"] or d["summary"]!=prev["summary"] or {c:r["rows_examined"] for c,r in reports.items()}!=prev["rows_examined"]:
        raise ValueError("six-cell replay mismatch")
    return reports,raws
def candidate_rows(report):
    rows=[]
    for target in report["targets"]:
        for c in CELLS:
            if target["strict_fixed_p_f"][c]:
                h=target["hits"][c]
                rows.append({"gene":target["approved_symbol"],"cell":c,"variant":h["variant"],"chr":h["chr"],"pos":h["pos"],"ref":h["ref"],"alt":h["alt"],"effect_allele":h["effect_allele"],"beta":h["beta"],"se":h["se"],"fixed_p":h["fixed_p"],"qval":h["qval"],"f_proxy":h["descriptive_f"],"status":"SCREEN_ONLY"})
    return rows
def run(audit_path,end_path,ext_path,out):
    meta=unpack(Path(audit_path).read_bytes(),AUDIT_SHA,"record-14908182.json")
    end=load_end(Path(end_path).read_bytes())
    mapping={g:t["ensembl"] for g,t in index(end).items()}
    reports,raws=replay_prior(meta,Path(ext_path).read_bytes(),mapping)
    if reports["End"]["targets"]!=end["targets"] or reports["End"]["rows_examined"]!=end["rows_examined"]:
        raise ValueError("End baseline mismatch")
    f=source_file(meta,"Inh");raw=download(14908182,f)
    reports["Inh"]=scan(raw,mapping);raws["Inh"]=raw
    report=summarize(reports,CELLS)
    report.update({"source_record":14908182,"prior_artifacts":[15321284083,15321533291,15322810102],
      "source_files":{c:source_file(meta,c) for c in CELLS},
      "raw_sha256":{c:hashlib.sha256(raws[c]).hexdigest() for c in CELLS},
      "rows_examined":{c:reports[c]["rows_examined"] for c in CELLS},
      "prior_six_cell_comparison_reproduced":True,
      "qval_definition":"Published random-effect q-value; not fixed-effect q",
      "scope":"Descriptive top association screen; no independent replication or cell-specificity inference",
      "mr_ready":False,"coloc_ready":False,"production_promoted":False})
    rows=candidate_rows(report)
    if len(rows)!=sum(report["summary"]["strict"].values()): raise ValueError("candidate export count mismatch")
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/"report.json").write_text(json.dumps(report,indent=2),encoding="utf8")
    for c in CELLS: (out/source_file(meta,c)["name"]).write_bytes(raws[c])
    with (out/"mr_screen_candidates.tsv").open("w",encoding="utf8",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=["gene","cell","variant","chr","pos","ref","alt","effect_allele","beta","se","fixed_p","qval","f_proxy","status"],delimiter="\t")
        writer.writeheader();writer.writerows(rows)
    print(json.dumps(report))
if __name__=="__main__": run(*sys.argv[1:])
