"""Read-only integrity and continuity audit of OpenAlex cursor checkpoints."""
import argparse,json,sqlite3,pathlib,hashlib
from cursor_backfill import digest,canonical
def require(ok,msg):
    if not ok:raise ValueError(msg)
def audit(path):
    path=pathlib.Path(path).resolve()
    with sqlite3.connect(path.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
        require(db.execute('PRAGMA integrity_check').fetchone()[0]=='ok','integrity')
        config,cursor,done,n,pop=db.execute('SELECT config,cursor,done,pages,initial_count FROM state').fetchone()
        cfg=json.loads(config);require(cfg['schema']==2 and cfg['institution']=='https://openalex.org/I848706','scope')
        pages=db.execute('SELECT page,input_cursor,next_cursor,sha256,raw FROM pages ORDER BY page').fetchall()
        require(len(pages)==n,'page count')
        expected='*';seen=set();page_hashes=[];raw_ids={}
        for i,(page,inc,nxt,h,raw) in enumerate(pages,1):
            require(page==i and inc==expected and inc not in seen,'cursor continuity')
            seen.add(inc)
            response=json.loads(raw);require(digest(response)==h,'page digest')
            meta=response['meta'];require(meta['count']==pop and meta.get('next_cursor')==nxt,'page metadata')
            require(len(response['results'])<=cfg['page_size'],'page size')
            for w in response['results']:
                wid=w['id'];require(wid not in raw_ids,'repeated work')
                raw_ids[wid]=page
            expected=nxt;page_hashes.append(h)
        require(not pages or (bool(done) if not expected else True),'terminal cursor')
        require((cursor is None if done else cursor==expected),'state cursor')
        normalized={}
        for wid,doi,payload,page in db.execute('SELECT paper_id,doi,payload,first_page FROM publications'):
            p=json.loads(payload);require(p['paper_id']==wid and p['doi']==doi and p.get('promotion') is False,'normalized binding')
            require(cfg['start']<=p['publication_date']<=cfg['end'],'publication date')
            normalized[wid]=page
        require(normalized==raw_ids,'raw/normalized coverage')
        require(not done or len(normalized)==pop,'terminal population')
        return dict(config=cfg,pages=n,works=len(normalized),done=bool(done),population_at_start=pop,page_hashes=page_hashes,promotion=False)
def verify_resume(before,after):
    require(before['config']==after['config'],'scope changed')
    require(after['page_hashes'][:before['pages']]==before['page_hashes'],'prior page modified')
    require(after['pages']>=before['pages'] and after['works']>=before['works'],'checkpoint regressed')
    require(before['population_at_start'] is None or before['population_at_start']==after['population_at_start'],'population drift')
    require(not before['done'] or after==before,'terminal checkpoint changed')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--db',required=True);p.add_argument('--out',required=True);p.add_argument('--before');a=p.parse_args()
    result=audit(a.db)
    if a.before:verify_resume(json.loads(pathlib.Path(a.before).read_text()),result)
    pathlib.Path(a.out).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='page_hashes'}))
