"""Non-promoting exact department-label pilot against archived affiliation variants."""
import argparse,collections,json,pathlib,re,shutil,sqlite3,tempfile,unicodedata,zipfile
from qc_overlay_94 import check,sha,fsha
from population_orcid_audit import SKKU
from author_cross_scope import affiliation_key
ZIP_SHA='1dba8b72d87b62152bee252c4cc83bac0ff7a4b0b63ee164bdf41b953689a555'
DB_SHA='3948456c3db96080ecba263254554249843dfb9339f11ab1a59ce646baa3d82c'
REGISTRY=pathlib.Path(__file__).with_name('department_registry_pilot.json')
def load_registry():
    raw=REGISTRY.read_bytes();d=json.loads(raw);units=d['units']
    check(len(units)==58 and len({(r['parent'],r['name']) for r in units})==58,'registry scope')
    bylabel=collections.defaultdict(set);lookup={}
    for r in units:
        label=affiliation_key(r['name'])
        key=sha((r['parent']+'\n'+r['name']).encode())
        lookup[key]=r
        # Require a complete explicit department segment; bare broad subject names are not sufficient.
        alias=label if label.startswith('department of ') else 'department of '+label
        bylabel[alias].add(key)
    return raw,lookup,bylabel
def classify(raw,bylabel):
    segments=[affiliation_key(s).strip(' .') for s in re.split(r'[,;]',raw)]
    matches=set();hits=[]
    if not SKKU.search(raw):return 'NO_EXPLICIT_SKKU',matches,hits
    # Multiple institutions or nested organizations may occur within a single affiliation.
    # Exact segment matches are evidence candidates only, never confirmed institutional attribution.
    for s in segments:
        if s in bylabel:
            matches.update(bylabel[s]);hits.append(s)
    return ('EXACT_LABEL_CANDIDATE' if len(matches)==1 else 'MULTIPLE_LABEL_HOLD' if matches else 'UNMATCHED'),matches,hits
def run(archive,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    check(fsha(archive)==ZIP_SHA,'archive SHA')
    registry,lookup,bylabel=load_registry()
    counts=collections.Counter();occ=collections.Counter();unit_counts=collections.Counter();items=[]
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC')
        p=pathlib.Path(tmp)/'source.sqlite'
        with z.open('author_identity_evidence.sqlite') as s,p.open('xb') as d:shutil.copyfileobj(s,d)
        check(fsha(p)==DB_SHA,'DB SHA')
        with sqlite3.connect(p.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
            check(db.execute('PRAGMA integrity_check').fetchone()[0]=='ok','source integrity')
            for raw,gid,n in db.execute('SELECT raw_text,group_id,occurrence_count FROM affiliation_variant ORDER BY raw_text'):
                state,ids,hits=classify(raw,bylabel)
                counts[state]+=1;occ[state]+=n
                if state=='EXACT_LABEL_CANDIDATE':unit_counts[next(iter(ids))]+=1
                items.append(dict(raw_text=raw,group_id=gid,occurrence_count=n,decision=state,matched_unit_ids=sorted(ids),matched_segments=hits,official_department_verified=False))
        check(fsha(p)==DB_SHA,'source unchanged')
    check(len(items)==19371 and sum(occ.values())==96803 and not counts['NO_EXPLICIT_SKKU'],'coverage')
    data=''.join(json.dumps(x,ensure_ascii=False,sort_keys=True)+'\n' for x in items).encode()
    (out/'affiliation_label_candidates.jsonl').write_bytes(data)
    (out/'registry.json').write_bytes(registry)
    unit_summary=[dict(unit_id=k,**lookup[k],raw_variant_count=unit_counts[k]) for k in sorted(lookup)]
    (out/'unit_summary.json').write_text(json.dumps(unit_summary,ensure_ascii=False,indent=2))
    report=dict(status='DEPARTMENT_LABEL_PILOT_COMPLETE',registry_units=len(lookup),raw_variants=len(items),affiliation_occurrences=sum(occ.values()),variant_decisions=dict(counts),occurrence_decisions=dict(occ),units_with_candidate_matches=len(unit_counts),official_department_verified=0,identity_merges=0,production_promoted=False,registry_sha256=sha(registry),candidate_sha256=sha(data),source_db_sha256=DB_SHA,scope='Exact explicit department segments only, current official name snapshot, no historical or person-level attribution.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.archive,a.out)
