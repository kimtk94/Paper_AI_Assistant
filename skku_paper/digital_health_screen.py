"""Read-only evidence screening of 754 Digital Health department-linked PubMed records."""
import argparse,collections,json,pathlib,re,sqlite3,tempfile
from qc_overlay_94 import check,sha,fsha
from department_paper_links import extract,ro
from population_orcid_audit import ZIP_SHA as POP_ZIP,DB_SHA as POP_DB

LINK_ZIP='9122b44fb037e21a43e07be0179c2ea09c514d36329f23bdd00eac576c0f6228'
LINK_DB='09259ca42e59e01c92c442f492322da7812dcbebddd16a3b553d1b66dcafcc64'
UNIT='6327509170ab404393992734be8b97ba9bc5581305dfaffd984e611706f4913b'
RULES={
 'method':{
  'mendelian_randomization':r'\bmendelian randomi[sz]ation\b',
  'gwas':r'\b(?:GWAS|genome[- ]wide association stud(?:y|ies))\b',
  'qtl':r'\b(?:[epsm]QTLs?|quantitative trait loc(?:us|i))\b',
  'transcriptomics':r'\b(?:transcriptom\w*|RNA[- ]?seq(?:uencing)?)\b',
  'epigenomics':r'\b(?:epigenom\w*|DNA methylation|ATAC[- ]seq)\b',
  'proteomics':r'\bproteom\w*\b',
  'multiomics':r'\bmulti[- ]?omic\w*\b',
  'single_cell':r'\b(?:single[- ]cell|single[- ]nucleus|scRNA[- ]?seq|snRNA[- ]?seq)\b',
  'spatial':r'\bspatial transcriptom\w*\b',
  'cohort':r'\b(?:cohort stud(?:y|ies)|retrospective cohort|prospective cohort|population[- ]based cohort)\b',
  'claims':r'\b(?:insurance claims|administrative claims|claims database|health insurance database)\b',
  'radiomics':r'\bradiomic\w*\b',
  'machine_learning':r'\b(?:machine learning|deep learning|random forests?|gradient boosting|neural networks?|XGBoost|support vector machines?)\b',
  'survival_analysis':r'\b(?:Cox proportional hazards?|Kaplan[-– ]Meier|survival analysis)\b',
  'randomized_trial':r'\b(?:randomi[sz]ed controlled trial|randomi[sz]ed clinical trial)\b',
  'external_validation':r'\b(?:external validation|independent validation cohort|external test set)\b',
  'systematic_review':r'\b(?:systematic review|meta[- ]analysis)\b',
 },
 'disease':{
  'cancer':r'\b(?:cancer|carcinoma|neoplasm|tumou?r|malignan\w*|leukemia|lymphoma)\b',
  'stroke':r'\b(?:stroke|cerebral infarction)\b',
  'cardiovascular':r'\b(?:cardiovascular disease|heart failure|myocardial infarction|coronary artery disease|atrial fibrillation)\b',
  'ophthalmic':r'\b(?:glaucoma|retinopathy|macular degeneration|cataract)\b',
  'musculoskeletal':r'\b(?:osteoarthritis|osteoporosis|sarcopenia|musculoskeletal|rheumatoid arthritis)\b',
  'diabetes':r'\bdiabet\w*\b',
  'kidney':r'\b(?:chronic kidney disease|renal failure|CKD)\b',
 },
 'dataset_mention':{
  'uk_biobank':r'\bUK Biobank\b',
  'nhis':r'\b(?:NHIS|National Health Insurance Service)\b',
  'hira':r'\b(?:HIRA|Health Insurance Review and Assessment Service)\b',
  'knhanes':r'\b(?:KNHANES|Korea National Health and Nutrition Examination Survey)\b',
  'tcga':r'\b(?:TCGA|The Cancer Genome Atlas)\b',
  'gtex':r'\b(?:GTEx|Genotype[- ]Tissue Expression)\b',
  'mimic':r'\bMIMIC[- ](?:III|IV|CXR)\b',
  'finngen':r'\bFinnGen\b',
  'accession_geo':r'\bGSE[0-9]{3,9}\b',
  'accession_sra':r'\b(?:SRP|ERP|DRP|PRJNA|PRJEB|PRJDB)[0-9]{3,12}\b',
  'accession_proteome':r'\bPXD[0-9]{5,9}\b',
  'accession_gwas':r'\bGCST[0-9]{5,12}\b',
 }}
COMPILED={group:{label:re.compile(pat,re.I) for label,pat in rules.items()} for group,rules in RULES.items()}

def screen(record):
    title=record.get('title') or ''
    sections=record.get('abstract_sections') or []
    check(isinstance(title,str) and isinstance(sections,list),'source schema')
    fields={'title':title}
    for i,s in enumerate(sections):
        check(isinstance(s,dict) and isinstance(s.get('text') or '',str),'abstract schema')
        fields['abstract:'+str(i)]=s.get('text') or ''
    matches=[]
    for group,rules in COMPILED.items():
        for label,pat in rules.items():
            for field,value in fields.items():
                for m in pat.finditer(value):
                    matches.append(dict(group=group,label=label,field=field,start=m.start(),end=m.end(),mention=m.group()))
    return bool(any(v.strip() for k,v in fields.items() if k!='title')),matches

def selftest():
    a,m=screen({'title':'Mendelian randomization and GSE12345','abstract_sections':[{'text':'External validation in UK Biobank. No machine learning was performed.'}]})
    check(a and {x['label'] for x in m}=={'mendelian_randomization','accession_geo','external_validation','uk_biobank','machine_learning'},'positive screening')
    a,m=screen({'title':'Cohortless research with GSE and PXD','abstract_sections':[]})
    check(not a and not m,'negative screening')

def run(pop,links,out):
    selftest()
    check(fsha(pop)==POP_ZIP and fsha(links)==LINK_ZIP,'pinned archive hashes')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    summaries=collections.defaultdict(collections.Counter);years=collections.defaultdict(collections.Counter)
    counts=collections.Counter();keysets=collections.Counter();rows=[]
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'pop.sqlite';q=pathlib.Path(tmp)/'links.sqlite'
        extract(pop,'unified_pubmed_qc_overlay_546.sqlite',p,POP_DB)
        extract(links,'department_paper_evidence.sqlite',q,LINK_DB)
        with ro(q) as link,ro(p) as src:
            check(link.execute('SELECT name FROM unit WHERE unit_id=?',(UNIT,)).fetchone()==('Digital Health',),'unit identity')
            target=link.execute('SELECT DISTINCT p.pmid,p.source_sha256,p.canonical_year FROM paper p JOIN author_unit a USING(pmid) WHERE a.unit_id=? ORDER BY CAST(p.pmid AS INTEGER)',(UNIT,)).fetchall()
            check(len(target)==754 and len({x[0] for x in target})==754,'scope')
            for pmid,expected,year in target:
                entry=src.execute("SELECT raw_json,record_sha256,disposition FROM population_review WHERE pmid=?",(pmid,)).fetchone()
                check(entry is not None and sha(entry[0].encode())==entry[1]==expected and entry[2]=='STAGED_SOURCE_DATE_QC','source binding')
                rec=json.loads(entry[0]);check(str(rec['pmid'])==pmid,'pmid binding')
                abstract,matches=screen(rec)
                counts['screened']+=1;counts['abstract_present']+=abstract;counts['title_only']+=not abstract
                keysets.update(rec.keys())
                groups={g:sorted({m['label'] for m in matches if m['group']==g}) for g in RULES}
                for group,labels in groups.items():
                    counts[group+'_any']+=bool(labels)
                    summaries[group].update(labels)
                    for label in labels:years[group+':'+label][str(year)]+=1
                rows.append(dict(pmid=pmid,source_sha256=expected,source_year=year,title=rec.get('title'),doi=rec.get('doi'),abstract_present=abstract,review_status='METADATA_ONLY',evidence_status='LEXICAL_MENTION_CANDIDATE',dataset_access='NOT_VERIFIED',groups=groups,matches=matches))
        check(fsha(p)==POP_DB and fsha(q)==LINK_DB,'sources unchanged')
    data=''.join(json.dumps(r,ensure_ascii=False,sort_keys=True)+'\n' for r in rows).encode()
    (out/'screen.jsonl').write_bytes(data)
    report=dict(status='DIGITAL_HEALTH_SCREEN_COMPLETE',counts=dict(counts),group_counts={g:dict(summaries[g]) for g in RULES},year_counts={k:dict(v) for k,v in years.items()},source_keys=dict(keysets),unit_id=UNIT,pop_db_sha256=POP_DB,link_db_sha256=LINK_DB,rules_sha256=sha(json.dumps(RULES,sort_keys=True).encode()),output_sha256=sha(data),fulltext_reviewed=0,confirmed_methods=0,verified_datasets=0,production_promoted=False,scope='Lexical mentions only; may be negative, background, or references; absence is not proof of absence. No access, use, causal method or novelty confirmed.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pop',required=True);p.add_argument('--links',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.pop,a.links,a.out)
