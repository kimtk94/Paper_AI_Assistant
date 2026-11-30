"""Read-only identity evidence audit. No name-only merges or production promotion."""
import argparse, collections, hashlib, json, pathlib, re, sqlite3, tempfile, shutil, unicodedata, zipfile
from qc_overlay_94 import check,sha,fsha
ZIP_SHA='8fdb2e93fa0f0ba438405c2fff196c11ac58cfcbffb29145ee2a4ad3d3fe58a4'
DB_SHA='776c09545eee13bc42e9956b5d4215cea066912398f9461406e4c76d8d647a0b'
SKKU=re.compile(r'\bsung\s*kyun\s*kwan\s+university\b',re.I)
def orcid(value):
    s=re.sub(r'^https?://orcid\.org/','',str(value or '').strip(),flags=re.I).upper()
    if not re.fullmatch(r'\d{4}-\d{4}-\d{4}-\d{3}[\dX]',s):return None
    digits=s.replace('-','');total=0
    for d in digits[:-1]:total=(total+int(d))*2
    n=(12-total%11)%11
    return s if digits[-1]==('X' if n==10 else str(n)) else None
def name_key(a):
    return tuple(' '.join(unicodedata.normalize('NFC',a.get(k) or '').casefold().split()) for k in ('last_name','fore_name'))
def run(archive,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(fsha(archive)==ZIP_SHA,'archive SHA')
    stats=collections.Counter();all_ids=set();skku_ids=set();names=collections.defaultdict(set);papers=collections.defaultdict(set);aff=collections.Counter();multi=set()
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC')
        p=pathlib.Path(tmp)/'base.sqlite'
        with z.open('unified_pubmed_qc_overlay_546.sqlite') as a,p.open('xb') as b:shutil.copyfileobj(a,b)
        check(fsha(p)==DB_SHA,'DB SHA')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
            for pmid,raw,h in db.execute("SELECT pmid,raw_json,record_sha256 FROM population_review WHERE disposition='STAGED_SOURCE_DATE_QC' ORDER BY CAST(pmid AS INTEGER)"):
                check(sha(raw.encode())==h,'record hash')
                r=json.loads(raw);stats['papers']+=1
                stats['incomplete_author_lists']+=not r.get('author_list_complete',False)
                for a in r['authors']:
                    stats['author_occurrences']+=1
                    affiliations=a.get('affiliations') or []
                    explicit=[v for v in affiliations if SKKU.search(v)]
                    if bool(explicit)!=bool(a.get('skku_explicit_phrase')):stats['affiliation_flag_disagreements']+=1
                    ids=set()
                    for i in a.get('identifiers') or []:
                        if str(i.get('source')).upper()!='ORCID':continue
                        stats['orcid_tags']+=1
                        v=orcid(i.get('value'))
                        if v:ids.add(v)
                        else:stats['invalid_orcid_tags']+=1
                    all_ids.update(ids)
                    if not explicit:continue
                    stats['skku_explicit_author_occurrences']+=1
                    aff.update(set(explicit))
                    if not ids:continue
                    stats['skku_valid_orcid_occurrences']+=1
                    skku_ids.update(ids)
                    if len(ids)>1:
                        stats['skku_multi_orcid_occurrences']+=1;multi.update(ids)
                    for v in ids:
                        names[v].add(name_key(a));papers[v].add(pmid)
        check(fsha(p)==DB_SHA,'source unchanged')
    check(stats['papers']==25628,'strict population')
    conflicts={v for v in skku_ids if len(names[v])!=1 or any(not all(n) for n in names[v]) or v in multi}
    candidates=sorted(skku_ids-conflicts)
    output=[dict(orcid=v,name=list(next(iter(names[v]))),pmids=sorted(papers[v],key=int),status='SOURCE_ID_CANDIDATE_NOT_MERGED') for v in candidates]
    data=''.join(json.dumps(x,ensure_ascii=False,sort_keys=True)+'\n' for x in output).encode()
    (out/'orcid_candidates.jsonl').write_bytes(data)
    (out/'affiliation_counts.json').write_text(json.dumps(aff,ensure_ascii=False,sort_keys=True))
    result=dict(status='ORCID_SOURCE_AUDIT_COMPLETE',scope='strict QC PubMed records; explicit SKKU affiliation per author; checksum is not identity confirmation',counts=dict(stats),all_valid_orcid_ids=len(all_ids),skku_valid_orcid_ids=len(skku_ids),skku_conflict_or_incomplete_ids=len(conflicts),skku_nonconflicting_source_ids=len(candidates),unique_explicit_affiliation_strings=len(aff),candidate_sha256=sha(data),source_db_sha256=DB_SHA,merged=0,production_promoted=False)
    (out/'report.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.archive,a.out)
