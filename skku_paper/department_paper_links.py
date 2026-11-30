"""Bind department label candidates to exact author occurrences, PMID and ORCID evidence."""
import argparse,collections,json,pathlib,sqlite3,tempfile,shutil,zipfile
from qc_overlay_94 import check,sha,fsha
from population_orcid_audit import orcid,SKKU,ZIP_SHA as POP_ZIP,DB_SHA as POP_DB
from department_label_pilot import classify,load_registry,ZIP_SHA as ID_ZIP,DB_SHA as ID_DB
LABEL_ZIP='a4bedc165c5605ddc71a245517f61874a2ec98d505067ec8d731d10cc9d6a670'
def extract(archive,member,path,expected):
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'archive CRC')
        with z.open(member) as a,path.open('xb') as b:shutil.copyfileobj(a,b)
    check(fsha(path)==expected,'database digest')
def ro(p):return sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True)
def run(pop,identity,label,out):
    check(fsha(pop)==POP_ZIP and fsha(identity)==ID_ZIP and fsha(label)==LABEL_ZIP,'pinned inputs')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    registry,units,bylabel=load_registry()
    with zipfile.ZipFile(label) as z:
        check(z.testzip() is None,'label CRC')
        rep=json.loads(z.read('report.json'));payload=z.read('affiliation_label_candidates.jsonl')
        check(rep['status']=='DEPARTMENT_LABEL_PILOT_COMPLETE' and rep['source_db_sha256']==ID_DB and sha(registry)==rep['registry_sha256'] and sha(payload)==rep['candidate_sha256'] and not rep['production_promoted'],'label binding')
        variants={r['raw_text']:r for r in map(json.loads,payload.splitlines())}
        check(len(variants)==19371,'variant count')
        for raw,r in variants.items():
            state,ids,hits=classify(raw,bylabel)
            check(state==r['decision'] and sorted(ids)==r['matched_unit_ids'] and hits==r['matched_segments'],'label replay')
    target=out/'department_paper_evidence.sqlite';seen=collections.Counter();counts=collections.Counter()
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'population.sqlite';q=pathlib.Path(tmp)/'identity.sqlite'
        extract(pop,'unified_pubmed_qc_overlay_546.sqlite',p,POP_DB)
        extract(identity,'author_identity_evidence.sqlite',q,ID_DB)
        with ro(q) as src:
            decisions=dict(src.execute('SELECT orcid,decision FROM identity_candidate'))
            check(len(decisions)==5325,'identity scope')
            id_links={(i,m,pos,h) for i,m,pos,h in src.execute('SELECT orcid,pmid,author_position,source_sha256 FROM occurrence WHERE explicit_skku=1')}
            check(len(id_links)==23336,'identity occurrence scope')
            check({a:(g,n) for a,g,n in src.execute('SELECT raw_text,group_id,occurrence_count FROM affiliation_variant')}=={a:(r['group_id'],r['occurrence_count']) for a,r in variants.items()},'variant source binding')
        with sqlite3.connect(target) as db,ro(p) as src:
            db.execute('PRAGMA foreign_keys=ON')
            db.executescript("""CREATE TABLE unit(unit_id TEXT PRIMARY KEY,name TEXT NOT NULL,parent TEXT NOT NULL,source_url TEXT NOT NULL);
CREATE TABLE paper(pmid TEXT PRIMARY KEY,source_sha256 TEXT NOT NULL,canonical_year INTEGER);
CREATE TABLE author_unit(pmid TEXT REFERENCES paper(pmid),author_position INTEGER,unit_id TEXT REFERENCES unit(unit_id),support_count INTEGER NOT NULL,author_multiple_units INTEGER NOT NULL CHECK(author_multiple_units IN(0,1)),PRIMARY KEY(pmid,author_position,unit_id));
CREATE TABLE author_unit_evidence(pmid TEXT,author_position INTEGER,unit_id TEXT,raw_affiliation TEXT NOT NULL,PRIMARY KEY(pmid,author_position,unit_id,raw_affiliation),FOREIGN KEY(pmid,author_position,unit_id) REFERENCES author_unit(pmid,author_position,unit_id));
CREATE TABLE author_unit_orcid(pmid TEXT,author_position INTEGER,unit_id TEXT,orcid TEXT NOT NULL,identity_decision TEXT NOT NULL,PRIMARY KEY(pmid,author_position,unit_id,orcid),FOREIGN KEY(pmid,author_position,unit_id) REFERENCES author_unit(pmid,author_position,unit_id));""")
            db.executemany('INSERT INTO unit VALUES(?,?,?,?)',[(k,r['name'],r['parent'],r['source_url']) for k,r in sorted(units.items())])
            for pmid,raw,h in src.execute("SELECT pmid,raw_json,record_sha256 FROM population_review WHERE disposition='STAGED_SOURCE_DATE_QC' ORDER BY CAST(pmid AS INTEGER)"):
                check(sha(raw.encode())==h,'record digest');counts['papers_scanned']+=1
                r=json.loads(raw);year=r.get('canonical_year')
                # Preserve source year if it is an in-scope integer; never infer a missing date.
                year=int(year) if str(year).isdigit() and 2020<=int(year)<=2026 else None
                for a in r['authors']:
                    pos=a['position'];matches=collections.defaultdict(list)
                    for aff in set(a.get('affiliations') or []):
                        if not SKKU.search(aff):continue
                        check(aff in variants,'unregistered affiliation')
                        seen[aff]+=1;v=variants[aff]
                        if v['decision']=='EXACT_LABEL_CANDIDATE':matches[v['matched_unit_ids'][0]].append(aff)
                    if not matches:continue
                    counts['matched_author_occurrences']+=1
                    counts['multi_unit_author_occurrences']+=len(matches)>1
                    ids={orcid(i.get('value')) for i in a.get('identifiers') or [] if str(i.get('source')).upper()=='ORCID'}-{None}
                    for i in ids:check(i in decisions and (i,pmid,pos,h) in id_links,'identity occurrence binding')
                    db.execute('INSERT OR IGNORE INTO paper VALUES(?,?,?)',(pmid,h,year))
                    for u,affs in sorted(matches.items()):
                        db.execute('INSERT INTO author_unit VALUES(?,?,?,?,?)',(pmid,pos,u,len(affs),int(len(matches)>1)))
                        db.executemany('INSERT INTO author_unit_evidence VALUES(?,?,?,?)',[(pmid,pos,u,aff) for aff in sorted(affs)])
                        db.executemany('INSERT INTO author_unit_orcid VALUES(?,?,?,?,?)',[(pmid,pos,u,i,decisions[i]) for i in sorted(ids)])
            check(counts['papers_scanned']==25628 and dict(seen)=={a:r['occurrence_count'] for a,r in variants.items()},'full affiliation occurrence replay')
            check(db.execute('SELECT count(*) FROM author_unit_evidence').fetchone()[0]==48487,'matched string occurrence total')
            db.commit();check(db.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not db.execute('PRAGMA foreign_key_check').fetchall(),'integrity')
            summary=[]
            for k,r in sorted(units.items()):
                n=db.execute('SELECT count(*),count(DISTINCT pmid) FROM author_unit WHERE unit_id=?',(k,)).fetchone()
                ids=db.execute("SELECT count(DISTINCT orcid),count(DISTINCT CASE WHEN identity_decision='CONSISTENT_ALL_STRICT_SOURCE' THEN orcid END) FROM author_unit_orcid WHERE unit_id=?",(k,)).fetchone()
                years=dict(db.execute('SELECT p.canonical_year,count(DISTINCT a.pmid) FROM author_unit a JOIN paper p USING(pmid) WHERE a.unit_id=? GROUP BY p.canonical_year',(k,)))
                summary.append(dict(**r,unit_id=k,author_unit_links=n[0],distinct_pmids=n[1],orcid_candidates=ids[0],consistent_orcid_candidates=ids[1],source_year_counts={str(y):c for y,c in years.items()}))
            for table in ('paper','author_unit','author_unit_evidence','author_unit_orcid'):counts[table]=db.execute('SELECT count(*) FROM '+table).fetchone()[0]
            counts['distinct_orcid_candidates']=db.execute('SELECT count(DISTINCT orcid) FROM author_unit_orcid').fetchone()[0]
            counts['distinct_consistent_orcid_candidates']=db.execute("SELECT count(DISTINCT orcid) FROM author_unit_orcid WHERE identity_decision='CONSISTENT_ALL_STRICT_SOURCE'").fetchone()[0]
        check(fsha(p)==POP_DB and fsha(q)==ID_DB,'sources unchanged')
    (out/'unit_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    result=dict(status='DEPARTMENT_PAPER_LINKS_VERIFIED',counts=dict(counts),registry_units=len(units),matched_units=sum(bool(r['distinct_pmids']) for r in summary),priority_units=[r for r in summary if r['name'] in ('Digital Health','Health Sciences and Technology','Clinical Research Design and Evaluation')],source_db_sha256=POP_DB,identity_db_sha256=ID_DB,label_archive_sha256=LABEL_ZIP,sqlite_sha256=fsha(target),official_affiliation_confirmed=0,identity_merges=0,production_promoted=False,scope='Exact single-label affiliation strings only. Author-level multiple unit candidates flagged; distinct PMID counts are not additive across units. Current labels do not establish historic affiliation or faculty status.')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pop',required=True);p.add_argument('--identity',required=True);p.add_argument('--label',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.pop,a.identity,a.label,a.out)
