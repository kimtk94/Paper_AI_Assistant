"""Replay all Digital Health lexical evidence; create deterministic review queue and research intersections."""
import argparse,collections,hashlib,json,pathlib,re,tempfile,zipfile
from qc_overlay_94 import check,sha,fsha
from department_paper_links import extract,ro
from population_orcid_audit import ZIP_SHA as POP_ZIP,DB_SHA as POP_DB
from digital_health_screen import screen,RULES,UNIT,LINK_ZIP,LINK_DB

SCREEN_ZIP='326889ce5e53eba4d55099f0ad912cf3f586b80017a48e1b916918d0dca5307d'
SCREEN_SHA='0003123ee86554b31be11a60e3a2c6565ff9ce1722166d60ef6507e5ed08a6b0'
PAIR_RULES={
 'stroke_gwas':('disease:stroke','method:gwas'),
 'stroke_mr':('disease:stroke','method:mendelian_randomization'),
 'stroke_qtl':('disease:stroke','method:qtl'),
 'kidney_stroke':('disease:kidney','disease:stroke'),
 'cancer_radiomics':('disease:cancer','method:radiomics'),
 'cancer_transcriptomics':('disease:cancer','method:transcriptomics'),
 'cancer_proteomics':('disease:cancer','method:proteomics'),
 'ophthalmic_transcriptomics':('disease:ophthalmic','method:transcriptomics'),
 'ophthalmic_mr':('disease:ophthalmic','method:mendelian_randomization'),
 'musculoskeletal_gwas':('disease:musculoskeletal','method:gwas'),
 'nhis_cohort':('dataset_mention:nhis','method:cohort'),
 'ukb_gwas':('dataset_mention:uk_biobank','method:gwas'),
 'mimic_ml':('dataset_mention:mimic','method:machine_learning'),
 'tcga_radiomics':('dataset_mention:tcga','method:radiomics'),
}
def dump(path,rows):
    data=''.join(json.dumps(x,ensure_ascii=False,sort_keys=True)+'\n' for x in rows).encode()
    path.write_bytes(data);return sha(data)
def rank(seed,pmid):return hashlib.sha256((seed+':'+pmid).encode()).hexdigest()
def run(pop,links,screenzip,out):
    check(fsha(pop)==POP_ZIP and fsha(links)==LINK_ZIP and fsha(screenzip)==SCREEN_ZIP,'pinned archives')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(screenzip) as z:
        check(z.testzip() is None,'screen CRC')
        report=json.loads(z.read('report.json'));data=z.read('screen.jsonl')
        check(report['status']=='DIGITAL_HEALTH_SCREEN_COMPLETE' and report['output_sha256']==sha(data)==SCREEN_SHA and report['unit_id']==UNIT and not report['production_promoted'],'screen provenance')
        check(report['pop_db_sha256']==POP_DB and report['link_db_sha256']==LINK_DB and report['rules_sha256']==sha(json.dumps(RULES,sort_keys=True).encode()),'rule and source provenance')
        rows=[json.loads(x) for x in data.splitlines()]
    check(len(rows)==754 and len({r['pmid'] for r in rows})==754,'scope')
    index={r['pmid']:r for r in rows};pairs=collections.defaultdict(list);strata=collections.defaultdict(list);records={}
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'pop.sqlite';q=pathlib.Path(tmp)/'links.sqlite'
        extract(pop,'unified_pubmed_qc_overlay_546.sqlite',p,POP_DB);extract(links,'department_paper_evidence.sqlite',q,LINK_DB)
        with ro(p) as src,ro(q) as link:
            target=link.execute('SELECT DISTINCT p.pmid,p.source_sha256,p.canonical_year FROM paper p JOIN author_unit a USING(pmid) WHERE a.unit_id=?',(UNIT,)).fetchall()
            check(len(target)==754 and {x[0] for x in target}==set(index),'exact unit coverage')
            totals=collections.Counter();group_counts=collections.defaultdict(collections.Counter);year_counts=collections.defaultdict(collections.Counter)
            for pmid,h,year in target:
                r=index[pmid]
                raw,rh,status=src.execute('SELECT raw_json,record_sha256,disposition FROM population_review WHERE pmid=?',(pmid,)).fetchone()
                check(sha(raw.encode())==rh==h==r['source_sha256'] and status=='STAGED_SOURCE_DATE_QC' and year==r['source_year'],'record binding')
                rec=json.loads(raw);abstract,matches=screen(rec)
                check(str(rec['pmid'])==pmid and rec.get('title')==r['title'] and rec.get('doi')==r['doi'],'record metadata')
                check(abstract==r['abstract_present'] and matches==r['matches'],'exact match replay')
                check(r['review_status']=='METADATA_ONLY' and r['dataset_access']=='NOT_VERIFIED','review state')
                groups={g:sorted({m['label'] for m in matches if m['group']==g}) for g in RULES}
                check(groups==r['groups'],'label replay')
                totals['screened']+=1;totals['abstract_present']+=abstract;totals['title_only']+=not abstract
                labels=set()
                for g,ls in groups.items():
                    totals[g+'_any']+=bool(ls);group_counts[g].update(ls)
                    for l in ls:
                        k=g+':'+l;labels.add(k);strata[k].append(pmid);year_counts[k][str(year)]+=1
                for name,required in PAIR_RULES.items():
                    if set(required)<=labels:pairs[name].append(pmid)
                if not groups['method']:strata['negative:method'].append(pmid)
                if not groups['dataset_mention']:strata['negative:dataset'].append(pmid)
                if not abstract:strata['missing:abstract'].append(pmid)
                records[pmid]=rec
            check(dict(totals)==report['counts'] and {g:dict(group_counts[g]) for g in RULES}==report['group_counts'] and {k:dict(v) for k,v in year_counts.items()}==report['year_counts'],'aggregate replay')
        check(fsha(p)==POP_DB and fsha(q)==LINK_DB,'sources unchanged')
    # Fixed hash ordering per stratum. Include negatives to support a future false-negative audit.
    selected=collections.defaultdict(list)
    for k,ids in sorted(strata.items()):
        n=10 if k.startswith(('negative:','missing:')) else 3
        for pmid in sorted(ids,key=lambda p:rank(k,p))[:n]:selected[pmid].append(k)
    queue=[]
    for pmid in sorted(selected,key=int):
        r=index[pmid];rec=records[pmid];evidence=[]
        for m in r['matches']:
            field=m['field'];value=(rec.get('title') or '') if field=='title' else rec['abstract_sections'][int(field.split(':')[1])]['text']
            start,end=m['start'],m['end'];check(value[start:end]==m['mention'],'context binding')
            evidence.append(dict(**m,context=value[max(0,start-100):end+100]))
        queue.append(dict(pmid=pmid,doi=r['doi'],title=r['title'],source_sha256=r['source_sha256'],strata=selected[pmid],groups=r['groups'],evidence=evidence,review_status='PENDING_MANUAL_REVIEW',method_used='NOT_VERIFIED',dataset_used='NOT_VERIFIED',dataset_access='NOT_VERIFIED'))
    intersection=[dict(label=k,required=list(v),count=len(pairs[k]),pmids=sorted(pairs[k],key=int)) for k,v in sorted(PAIR_RULES.items())]
    result=dict(status='DIGITAL_HEALTH_EVIDENCE_REPLAY_COMPLETE',replayed=len(rows),manual_review_queue=len(queue),manual_review_completed=0,precision='NOT_ESTIMATED',recall='NOT_ESTIMATED',strata={k:len(v) for k,v in sorted(strata.items())},sample_counts=dict(collections.Counter(k for r in queue for k in r['strata'])),intersections={r['label']:r['count'] for r in intersection},queue_sha256=dump(out/'review_queue.jsonl',queue),intersection_sha256=dump(out/'intersections.jsonl',intersection),source_screen_sha256=SCREEN_SHA,confirmed_methods=0,verified_datasets=0,production_promoted=False,scope='Exact automated replay, not semantic validation. Intersections are lexical co-mentions, not proven study methods or novelty. Review queue is stratified, not a prevalence estimate.')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pop',required=True);p.add_argument('--links',required=True);p.add_argument('--screen',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.pop,a.links,a.screen,a.out)
