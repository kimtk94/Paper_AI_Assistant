"""Offline replay of significant SingleBrain top-eQTL strength and eligibility."""
import argparse,collections,json,math,pathlib,statistics
from qc_overlay_94 import check,fsha
from singlebrain_ais_overlap import load,panel,ARCHIVE

def strength(r):
    b=float(r['fixed_beta']);se=float(r['fixed_sd']);p=float(r['fixed_p'])
    check(math.isfinite(b) and math.isfinite(se) and se>0 and 0<p<5e-8,'invalid source statistics')
    z=b/se;f=z*z;expected=math.erfc(abs(z)/math.sqrt(2))
    check(expected>0,'numerical underflow')
    delta=abs(math.log10(expected)-math.log10(p))
    check(delta<=.005,'reported P vs beta/SE disagreement')
    return dict(f_proxy=f,z=z,p_from_z=expected,abs_log10_p_delta=delta,passes_f10=f>10)
def run(archive,out):
    rows=load(archive);p=panel(rows)
    states=collections.Counter(r['state'] for r in p)
    check(len(p)==38 and states=={'ELIGIBLE':35,'HOLD_PALINDROMIC':3},'local replay scope')
    result=[]
    for r in p:
        for x in r['links']:
            st=strength(x)
            result.append(dict(**x,**st,variant={k:r[k] for k in ('chr','pos','ref','alt','rsid')},eligibility=r['state'],status='EXPLORATORY_STRENGTH_ONLY'))
    check(len(result)==54 and sum(r['eligibility']=='ELIGIBLE' for r in result)==51,'link coverage')
    check(all(r['passes_f10'] and r['qval']<.05 for r in result),'observed strength and qval replay')
    fs=[r['f_proxy'] for r in result]
    report=dict(status='SINGLEBRAIN_STRENGTH_REPLAY_COMPLETE',source_archive_sha256=ARCHIVE,significant_gene_cell_links=54,unique_variant_keys=38,eligible_variant_keys=35,palindromic_variant_keys=3,eligible_links=51,passes_f10=sum(r['passes_f10'] for r in result),f_min=min(fs),f_median=statistics.median(fs),f_max=max(fs),max_abs_log10_p_delta=max(r['abs_log10_p_delta'] for r in result),genes=dict(collections.Counter(r['gene'] for r in result)),cell_labels=dict(collections.Counter(r['cell'] for r in result)),ld_independence_verified=False,conditional_f_verified=False,winner_curse_corrected=False,mr_performed=False,coloc_performed=False,production_promoted=False,scope='Z squared proxy only; not a conditional F statistic or independent instrument. Top-association selection and overlapping EUR donor/cell samples retained. No GWAS readback or causal claims.')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    for name,obj in [('strength.json',result),('report.json',report)]:
        (out/name).write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.archive,a.out)
