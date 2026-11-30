"""Reproduce cross-scope ORCID audit and conservative affiliation-string grouping."""
import argparse,collections,json,pathlib,re,sqlite3,tempfile,shutil,unicodedata,zipfile
from qc_overlay_94 import check,sha,fsha
from population_orcid_audit import orcid,name_key,SKKU,ZIP_SHA,DB_SHA
PRIOR='8e9fb5aeef34387568bdfa9051976477d185eaf98260a5f616e070cf2f9373ee'
def affiliation_key(s):
    # Presentation normalization only. Preserve punctuation, department words and addresses.
    return ' '.join(unicodedata.normalize('NFC',s).casefold().split())
def run(archive,prior,out):
    check(fsha(archive)==ZIP_SHA and fsha(prior)==PRIOR,'pinned input archives')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(prior) as z:
        check(z.testzip() is None,'prior CRC')
        r=json.loads(z.read('report.json'));payload=z.read('orcid_candidates.jsonl')
        check(r['status']=='ORCID_SOURCE_AUDIT_COMPLETE' and r['source_db_sha256']==DB_SHA and r['merged']==0 and not r['production_promoted'] and sha(payload)==r['candidate_sha256'],'prior report')
        previous={e['orcid'] for e in map(json.loads,payload.splitlines())}
        check(len(previous)==4805,'prior count')
        prior_aff=json.loads(z.read('affiliation_counts.json'))
    records=collections.defaultdict(list);skku=set();aff=collections.Counter();papers=0
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'base CRC')
        source=pathlib.Path(tmp)/'source.sqlite'
        with z.open('unified_pubmed_qc_overlay_546.sqlite') as a,source.open('xb') as b:shutil.copyfileobj(a,b)
        check(fsha(source)==DB_SHA,'source hash')
        with sqlite3.connect(source.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
            for pmid,raw,h in db.execute("SELECT pmid,raw_json,record_sha256 FROM population_review WHERE disposition='STAGED_SOURCE_DATE_QC' ORDER BY CAST(pmid AS INTEGER)"):
                check(sha(raw.encode())==h,'record hash');papers+=1
                for a in json.loads(raw)['authors']:
                    ids={orcid(i.get('value')) for i in a.get('identifiers') or [] if str(i.get('source')).upper()=='ORCID'}-{None}
                    affiliations=a.get('affiliations') or [];explicit=[v for v in affiliations if SKKU.search(v)]
                    aff.update(set(explicit))
                    if explicit:skku.update(ids)
                    for i in ids:records[i].append((pmid,a['position'],h,int(bool(explicit)),name_key(a),affiliations,int(len(ids)>1)))
        check(fsha(source)==DB_SHA,'source unchanged')
    check(papers==25628 and len(skku)==5325 and dict(aff)==prior_aff,'prior population and affiliation replay')
    target=out/'author_identity_evidence.sqlite'
    counts=collections.Counter();links=collections.Counter();prior_rebuilt=set()
    with sqlite3.connect(target) as c:
        c.execute('PRAGMA foreign_keys=ON')
        c.executescript("""CREATE TABLE identity_candidate(orcid TEXT PRIMARY KEY,prior_consistent INTEGER NOT NULL,decision TEXT NOT NULL,skku_name_count INTEGER NOT NULL,all_name_count INTEGER NOT NULL,skku_occurrences INTEGER NOT NULL,all_occurrences INTEGER NOT NULL,merged INTEGER NOT NULL CHECK(merged=0)); CREATE TABLE occurrence(orcid TEXT NOT NULL REFERENCES identity_candidate(orcid),pmid TEXT NOT NULL,author_position INTEGER NOT NULL,source_sha256 TEXT NOT NULL,explicit_skku INTEGER NOT NULL,name_key_json TEXT NOT NULL,affiliations_json TEXT NOT NULL,multi_id INTEGER NOT NULL,PRIMARY KEY(orcid,pmid,author_position)); CREATE TABLE affiliation_group(group_id TEXT PRIMARY KEY,normalized_key TEXT NOT NULL UNIQUE,raw_variant_count INTEGER NOT NULL,occurrence_count INTEGER NOT NULL,official_department_verified INTEGER NOT NULL CHECK(official_department_verified=0)); CREATE TABLE affiliation_variant(raw_text TEXT PRIMARY KEY,group_id TEXT NOT NULL REFERENCES affiliation_group(group_id),occurrence_count INTEGER NOT NULL);""")
        for i in sorted(skku):
            rows=records[i];local=[r for r in rows if r[3]]
            sn={r[4] for r in local};an={r[4] for r in rows}
            lc=len(sn)==1 and all(all(v) for v in sn) and not any(r[6] for r in local)
            ac=len(an)==1 and all(all(v) for v in an) and not any(r[6] for r in rows)
            if lc:prior_rebuilt.add(i)
            decision='CONSISTENT_ALL_STRICT_SOURCE' if ac else 'NEW_CROSS_SCOPE_CONFLICT' if lc else 'PRIOR_CONFLICT_OR_INCOMPLETE'
            counts[decision]+=1;links['all']+=len(rows);links['skku']+=len(local);links['other']+=len(rows)-len(local)
            c.execute('INSERT INTO identity_candidate VALUES(?,?,?,?,?,?,?,0)',(i,int(lc),decision,len(sn),len(an),len(local),len(rows)))
            c.executemany('INSERT INTO occurrence VALUES(?,?,?,?,?,?,?,?)',[(i,r[0],r[1],r[2],r[3],json.dumps(r[4],ensure_ascii=False),json.dumps(r[5],ensure_ascii=False),r[6]) for r in rows])
        check(prior_rebuilt==previous and dict(counts)=={'CONSISTENT_ALL_STRICT_SOURCE':4705,'NEW_CROSS_SCOPE_CONFLICT':100,'PRIOR_CONFLICT_OR_INCOMPLETE':520},'cross-scope replay')
        check(dict(links)=={'all':25999,'skku':23336,'other':2663},'link replay')
        grouped=collections.defaultdict(list)
        for raw,n in sorted(aff.items()):grouped[affiliation_key(raw)].append((raw,n))
        for key,variants in sorted(grouped.items()):
            gid=sha(key.encode())
            c.execute('INSERT INTO affiliation_group VALUES(?,?,?,?,0)',(gid,key,len(variants),sum(n for _,n in variants)))
            c.executemany('INSERT INTO affiliation_variant VALUES(?,?,?)',[(raw,gid,n) for raw,n in variants])
        check(c.execute('SELECT count(*) FROM affiliation_variant').fetchone()[0]==len(aff)==19371,'raw affiliation coverage')
        check(c.execute('SELECT sum(occurrence_count) FROM affiliation_group').fetchone()[0]==sum(aff.values()),'affiliation occurrence coverage')
        check(c.execute('SELECT count(*) FROM occurrence').fetchone()[0]==links['all'],'link counts')
        c.commit();check(c.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not c.execute('PRAGMA foreign_key_check').fetchall(),'integrity')
    result=dict(status='CROSS_SCOPE_AND_AFFILIATION_GROUPS_VERIFIED',papers=papers,candidate_ids=len(skku),previous_consistent_reproduced=len(prior_rebuilt),decisions=dict(counts),occurrence_links=dict(links),raw_affiliation_strings=len(aff),normalized_affiliation_groups=len(grouped),grouped_variant_reduction=len(aff)-len(grouped),affiliation_occurrences=sum(aff.values()),official_department_verified=0,merged=0,production_promoted=False,source_sha256=DB_SHA,prior_sha256=PRIOR,sqlite_sha256=fsha(target),scope='Strict PubMed author records only. NFC/case/whitespace groups are not verified departments or identities.')
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--prior',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.archive,a.prior,a.out)
