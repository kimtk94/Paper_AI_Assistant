"""Read-only SingleBrain significant top-variant vs indexed GIGASTROKE AIS audit."""
import argparse,collections,csv,json,math,pathlib,re,sys,time,zipfile
import yaml
from urllib.parse import urljoin
from qc_overlay_94 import check,fsha
ARCHIVE='19912d048e612c8e560c818a3a70e6e1a7e9c9bd90444c28fbe2fac3d54884ac'
HELPER_COMMIT='81c9a0760c185f8c6f357a70e7c199f172df1015'
STUDIES={'EUR_AIS':('GCST90104540','European'),'EAS_AIS':('GCST90104545','East Asian')}
CAP=96*1024*1024
def load(archive):
    check(fsha(archive)==ARCHIVE,'archive hash')
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC')
        rep=json.loads(z.read('report.json'));rows=json.loads(z.read('gene_cell_results.json'));prov=json.loads(z.read('file_provenance.json'))
    check(rep['status']=='SINGLEBRAIN_TOP_SCREEN_COMPLETE' and rep['genes_mapped']==15 and rep['files_verified']==36 and not rep['production_promoted'],'source report')
    sources={r['file']:r['sha256'] for r in prov}
    check(len(sources)==36 and len(rows)==len({(r['gene'],r['cell']) for r in rows})==540,'scope')
    found=[r for r in rows if r['state']=='TOP_ASSOCIATION_FOUND']
    check(len(found)==299 and all(sources[r['source']]==r['source_sha256'] for r in rows),'file source binding')
    sig=[r for r in found if r['fixed_p_lt_5e8']]
    check(len(sig)==54 and all((r['fixed_p']<5e-8)==r['fixed_p_lt_5e8'] for r in found),'fixed significance family')
    check(sum(r['qval_lt_005'] for r in found)==208 and len({r['gene'] for r in sig})==9,'source count')
    return sig
def panel(rows):
    grouped=collections.defaultdict(list)
    for r in rows:
        ch=str(r['chrom']).removeprefix('chr');pos=r['pos'];ref=r['ref'].upper();alt=r['alt'].upper();rs=r['variant_id'].lower()
        key=(ch,pos,ref,alt,rs)
        check(r['genome_build']=='GRCh38' and r['ancestry']=='EUR' and r['effect_allele'].upper() in (ref,alt),'QTL source identity')
        grouped[key].append(r)
    panel=[]
    for (ch,pos,ref,alt,rs),links in sorted(grouped.items()):
        state='ELIGIBLE'
        if not re.fullmatch(r'rs[0-9]+',rs):state='HOLD_RSID'
        elif not re.fullmatch(r'(?:[1-9]|1[0-9]|2[0-2])',ch) or pos<=0:state='HOLD_CHROMOSOME'
        elif len(ref)!=1 or len(alt)!=1 or ref==alt or not set(ref+alt)<=set('ACGT'):state='HOLD_NON_SNV'
        elif set(ref+alt) in (set('AT'),set('CG')):state='HOLD_PALINDROMIC'
        panel.append(dict(chr=ch,pos=pos,ref=ref,alt=alt,rsid=rs,state=state,links=[dict(gene=r['gene'],cell=r['cell'],effect_allele=r['effect_allele'],fixed_beta=r['fixed_beta'],fixed_sd=r['fixed_sd'],fixed_p=r['fixed_p'],qval=r['qval']) for r in links]))
    check(sum(len(r['links']) for r in panel)==54,'preserved links')
    return panel
def extract(helper,study,panel):
    acc,ancestry=STUDIES[study];out=dict(study=study,accession=acc,source_status='HOLD_SOURCE',rows=[],bytes_ranges=0)
    try:
        directory=helper.BASE+acc+'/harmonised/'
        html,_=helper.get(directory,2000000)
        names=sorted(set(re.findall(r'href=["\']([^"\']+\.h\.tsv\.gz)["\']',html.decode())))
        check(len(names)==1 and re.fullmatch(re.escape(acc)+r'[^/]*\.h\.tsv\.gz',names[0]),'file identity')
        url=urljoin(directory,names[0]);check(url.startswith(directory),'directory escape')
        time.sleep(4);meta,_=helper.get(url+'-meta.yaml',200000);md=yaml.safe_load(meta)
        check(md.get('gwas_id')==acc and md.get('data_file_name')==names[0] and md.get('genome_assembly')=='GRCh38' and md.get('is_harmonised') is True,'metadata identity')
        check(md.get('trait_description')==['Ischemic stroke'] and {a for r in md.get('samples',[]) for a in r.get('sample_ancestry_category',[])}=={ancestry},'phenotype ancestry')
        time.sleep(4);idx,_=helper.get(url+'.tbi',8000000);tbi=helper.parse_index(idx)
        time.sleep(4);first,cr=helper.get(url,65536,(0,65535));total=int(cr.rsplit('/',1)[1])
        hdr=helper.parse_bgzf_range(first,0,0)['data_lines'].readline().lstrip('#').rstrip('\r\n').split('\t')
        check(len(set(hdr))==len(hdr),'duplicate header');f=helper.source_fields(hdr,tbi);check(f['rsid'] is not None,'rsID field')
        out.update(source_status='INDEXED_SOURCE_READY',source=url,metadata_sha256=helper.sha(meta),index_sha256=helper.sha(idx),header_sha256=helper.sha(first),publisher_full_file_md5=md.get('data_file_md5sum'),full_file_verified=False)
    except Exception as e:
        out['source_error']=str(e)[:240]
    for r in panel:
        row={k:r[k] for k in ('chr','pos','ref','alt','rsid','state')}
        if r['state']!='ELIGIBLE':row['status']=r['state']
        elif out['source_status']!='INDEXED_SOURCE_READY':row['status']='HOLD_SOURCE'
        else:
            try:
                span=helper.indexed_span(tbi,r['chr'],r['pos'],r['pos'],total)
                check(span is not None,'no indexed chunk')
                a,b,x,y=span;check(out['bytes_ranges']+b-a+1<=CAP,'study byte cap')
                out['bytes_ranges']+=b-a+1
                time.sleep(5);raw,cr=helper.get(url,b-a+1,(a,b))
                row.update(range=cr,range_sha256=helper.sha(raw))
                matches=[]
                for vals in csv.reader(helper.parse_bgzf_range(raw,x,y)['data_lines'],delimiter='\t'):
                    if len(vals)!=len(hdr):continue
                    d=dict(zip(hdr,vals))
                    if d[f['chr']].removeprefix('chr')==r['chr'] and d[f['pos']]==str(r['pos']) and {d[f['ea']].upper(),d[f['oa']].upper()}=={r['ref'],r['alt']} and d[f['rsid']].strip().lower()==r['rsid']:matches.append(d)
                if len(matches)!=1:row['status']='HOLD_NO_UNIQUE_EXACT_ROW';row['matching_rows']=len(matches)
                else:row.update(helper.orient(matches[0],f,r,r['rsid']))
            except Exception as e:row.update(status='HOLD_VARIANT',reason=str(e)[:180])
        out['rows'].append(row)
    check(len(out['rows'])==len(panel),'denominator')
    out['counts']=dict(collections.Counter(r['status'] for r in out['rows']))
    return out
def run(archive,helperdir,out):
    sys.path.insert(0,str(pathlib.Path(helperdir).resolve()))
    import fixed_subtype_indexed as helper
    rows=load(archive);p=panel(rows)
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    (out/'panel.json').write_text(json.dumps(p,indent=2,sort_keys=True)+'\n')
    studies={}
    for study in STUDIES:
        studies[study]=extract(helper,study,p)
        (out/(study+'.json')).write_text(json.dumps(studies[study],indent=2,sort_keys=True,allow_nan=False)+'\n')
    status='INDEXED_AIS_AUDIT_COMPLETE' if all(x['source_status']=='INDEXED_SOURCE_READY' and not x['counts'].get('HOLD_VARIANT',0) for x in studies.values()) else 'HOLD_PARTIAL'
    result=dict(status=status,significant_gene_cell_links=54,unique_variant_keys=len(p),panel_states=dict(collections.Counter(r['state'] for r in p)),studies={k:dict(counts=v['counts'],bytes_ranges=v['bytes_ranges'],source_status=v['source_status']) for k,v in studies.items()},helper_commit=HELPER_COMMIT,mr_performed=False,coloc_performed=False,production_promoted=False,scope='Exact coordinate/rsID/allele-pair harmonised row readback only, no independent LD, FASTA, complete file verification, causality or replication; EUR QTL only. Same variant across cells is not independent. Missing rows are not zero.')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True),flush=True)
    return status=='INDEXED_AIS_AUDIT_COMPLETE'
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--archive',required=True);a.add_argument('--helperdir',required=True);a.add_argument('--out',required=True);v=a.parse_args();raise SystemExit(0 if run(v.archive,v.helperdir,v.out) else 1)
