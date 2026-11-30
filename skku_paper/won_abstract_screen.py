"""Read-only abstract term screening; not methods or identity verification."""
import argparse, collections, csv, hashlib, io, json, re, sqlite3, tempfile, zipfile
from pathlib import Path

ANCHOR_SHA = '5e92f29ee8280c0decbff222c8caadf7fbc96d34c7f097218ee5becb2b966dde'
STAGING_SHA = '66bec60d563b9798c7823e0187638d5afc73b2d826eb4873abd8eaafd93f9eb6'
ORCID = '0000-0001-5719-0552'
PATTERNS = {
 'GWAS': r'\bGWAS\b|genome-wide association stud(?:y|ies)',
 'PheWAS': r'\bPheWAS\b|phenome-wide association stud(?:y|ies)',
 'MR': r'Mendelian randomi[sz]ation|\bMR\b',
 'QTL': r'\b(?:eQTL|pQTL|sQTL|edQTL|QTL)s?\b|quantitative trait loci',
 'Colocalization': r'colocali[sz]\w*',
 'Polygenic score': r'polygenic (?:risk )?scores?|\bPRS\b|\bPGS\b',
 'WGS': r'whole-genome sequencing|\bWGS\b',
 'Single-cell': r'single[- ](?:cell|nucleus|nuclei)',
 'Deep learning': r'deep learning|neural network',
 'Meta-analysis': r'meta[- ]analys(?:is|es)',
 'UK Biobank': r'\bUK Biobank\b|U\.K\. Biobank|\bUKB\b',
 'GTEx': r'\bGTEx\b|Genotype-Tissue Expression',
 'TCGA': r'\bTCGA\b|The Cancer Genome Atlas',
 'FinnGen': r'\bFinnGen\b',
}
def need(ok, msg):
    if not ok: raise ValueError(msg)
def digest(b): return hashlib.sha256(b).hexdigest()
def checked(path, expected):
    need(digest(Path(path).read_bytes()) == expected, 'archive digest')
    z=zipfile.ZipFile(path); need(z.testzip() is None, 'archive CRC'); return z
def run(a):
    with checked(a.anchors, ANCHOR_SHA) as z:
        report=json.loads(z.read('report.json')); raw=z.read('faculty_paper_link_candidates.csv')
        need(digest(raw)==report['faculty_paper_link_candidates.csv_sha256'] and not report['identity_merges'], 'anchor lineage')
        links=[r for r in csv.DictReader(io.StringIO(raw.decode())) if r['orcid']==ORCID]
    need(len(links)==len({r['paper_id'] for r in links})==19, 'link scope')
    out=[]
    with tempfile.TemporaryDirectory() as t, checked(a.staging, STAGING_SHA) as z:
        report=json.loads(z.read('report.json')); db=Path(z.extract('staging_9988.sqlite',t))
        need(digest(db.read_bytes())==report['sqlite_sha256'] and not report['production_promoted'], 'SQLite lineage')
        with sqlite3.connect(db.as_uri()+'?mode=ro',uri=True) as c:
            c.row_factory=sqlite3.Row
            need(c.execute('pragma integrity_check').fetchone()[0]=='ok' and not c.execute('pragma foreign_key_check').fetchone(), 'SQLite integrity')
            for l in links:
                r=c.execute('''select p.paper_id,p.pmid,p.doi,p.title,p.abstract,p.work_type,p.promotion,s.canonical_year,s.canonical_year_basis,e.identifiers_json,e.explicit_skku_phrase from publications p join pubmed_source_details s using(paper_id) join pubmed_author_evidence e using(paper_id) where p.paper_id=? and e.ordinal=?''',(l['paper_id'],l['ordinal'])).fetchone()
                need(r and r['explicit_skku_phrase']==1 and any(x['source']=='ORCID' and x['value']==ORCID for x in json.loads(r['identifiers_json'])) and not r['promotion'], 'author evidence')
                types=json.loads(r['work_type']); kind='CORRECTION' if 'Published Erratum' in types else 'PREPRINT' if 'Preprint' in types else 'ARTICLE'
                abstract=r['abstract'] or ''; hits={k:sorted({m.group(0) for m in re.finditer(v,abstract,re.I)}) for k,v in PATTERNS.items()} if kind!='CORRECTION' else {}
                out.append(dict(paper_id=r['paper_id'],pmid=r['pmid'],doi=r['doi'],title=r['title'],year=r['canonical_year'],year_basis=r['canonical_year_basis'],kind=kind,abstract_available=bool(abstract),abstract_sha256=digest(abstract.encode()) if abstract else None,term_hits={k:v for k,v in hits.items() if v},source='https://pubmed.ncbi.nlm.nih.gov/'+r['pmid']+'/',review_status='ABSTRACT_TERM_SCREEN_ONLY' if abstract and kind!='CORRECTION' else 'METADATA_ONLY',method_verification='NOT_VERIFIED',dataset_access='NOT_VERIFIED'))
            seed_membership={pmid:bool(c.execute('select 1 from publications where pmid=?',(pmid,)).fetchone()) for pmid in ('34613391','41006202')}
    counts=collections.Counter(r['kind'] for r in out); need(counts=={'ARTICLE':16,'PREPRINT':1,'CORRECTION':2},'type counts')
    need(sum(r['abstract_available'] for r in out)==17,'abstract coverage')
    need(not any(seed_membership.values()),'external seed membership changed')
    target=Path(a.out);target.mkdir(exist_ok=False,parents=True)
    (target/'screen.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False,sort_keys=True)+'\n' for r in out),encoding='utf8')
    result=dict(status='ABSTRACT_TERM_SCREEN_STAGING',records=len(out),kind_counts=dict(counts),abstracts_screened=17,term_counts=dict(collections.Counter(k for r in out for k in r['term_hits'])),external_seed_membership=seed_membership,methods_verified=0,data_access_verified=0,production_promoted=False,screen_sha256=digest((target/'screen.jsonl').read_bytes()))
    (target/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for x in ('anchors','staging','out'):p.add_argument('--'+x,required=True)
    run(p.parse_args())
