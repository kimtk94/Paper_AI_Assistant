"""Join reviewed provider policy to lexical mentions without asserting data use or access."""
import argparse,collections,json,pathlib,zipfile
from urllib.parse import urlsplit
from qc_overlay_94 import check,sha,fsha
from digital_health_evidence_audit import SCREEN_ZIP,SCREEN_SHA
REGISTRY=pathlib.Path(__file__).with_name('digital_health_dataset_policy.json')
ALLOWED={'nhis':{'www.nhis.or.kr'},'uk_biobank':{'www.ukbiobank.ac.uk','community.ukbiobank.ac.uk'},'mimic':{'www.physionet.org','physionet.org'},'hira':{'opendata.hira.or.kr'},'tcga':{'gdc.cancer.gov'},'knhanes':{'knhanes.kdca.go.kr'}}
def write(path,rows):
    payload=''.join(json.dumps(r,sort_keys=True,ensure_ascii=False)+'\n' for r in rows).encode()
    path.write_bytes(payload);return sha(payload)
def run(archive,out):
    check(fsha(archive)==SCREEN_ZIP,'screen archive')
    registry=json.loads(REGISTRY.read_text());policies={r['id']:r for r in registry['datasets']}
    check(len(registry['datasets'])==len(policies)==6 and set(policies)==set(ALLOWED),'policy scope')
    check(registry['checked_date']=='2026-11-30' and registry['status']=='OFFICIAL_POLICY_REVIEWED','policy date')
    for k,p in policies.items():
        check(p['policy_urls'] and all(urlsplit(u).scheme=='https' and urlsplit(u).hostname in ALLOWED[k] for u in p['policy_urls']),'official source domains')
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None,'CRC');data=z.read('screen.jsonl');rep=json.loads(z.read('report.json'))
        check(sha(data)==SCREEN_SHA==rep['output_sha256'] and rep['status']=='DIGITAL_HEALTH_SCREEN_COMPLETE' and not rep['production_promoted'],'screen binding')
    rows=[json.loads(x) for x in data.splitlines()]
    check(len(rows)==len({r['pmid'] for r in rows})==754,'scope')
    mentions=[];counts=collections.Counter();ids=set()
    for r in rows:
        check(r['dataset_access']=='NOT_VERIFIED','source access status')
        labels=set(r['groups']['dataset_mention'])
        check(labels<=set(policies),'unreviewed provider')
        for k in sorted(labels):
            ev=[m for m in r['matches'] if m['group']=='dataset_mention' and m['label']==k]
            check(bool(ev),'mention evidence')
            p=policies[k];counts[k]+=1;ids.add(r['pmid'])
            mentions.append(dict(pmid=r['pmid'],doi=r['doi'],title=r['title'],source_sha256=r['source_sha256'],provider=k,policy_checked_date=registry['checked_date'],policy_status='OFFICIAL_POLICY_REVIEWED',access_class=p['access_class'],cloud_raw=p['cloud_raw'],dataset_version='NOT_VERIFIED',dataset_used='NOT_VERIFIED',actual_access='NOT_VERIFIED',evidence=ev))
    check(dict(counts)==rep['group_counts']['dataset_mention']=={k:p['expected_mentions'] for k,p in policies.items()} and len(ids)==rep['counts']['dataset_mention_any']==99,'complete provider coverage')
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=False)
    (out/'provider_policy.json').write_bytes(REGISTRY.read_bytes())
    report=dict(status='DATASET_POLICY_JOIN_COMPLETE',provider_policies=len(policies),paper_candidates=len(ids),provider_paper_links=len(mentions),counts=dict(counts),actual_access_verified=0,confirmed_dataset_use=0,downloads=0,production_promoted=False,policy_sha256=fsha(REGISTRY),source_screen_sha256=SCREEN_SHA,output_sha256=write(out/'provider_mentions.jsonl',mentions),scope='Manually reviewed official provider policies as of registry date; policy join only, not independent live HTTP verification, data download or paper-level access verification.')
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report,sort_keys=True),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--screen',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.screen,a.out)
