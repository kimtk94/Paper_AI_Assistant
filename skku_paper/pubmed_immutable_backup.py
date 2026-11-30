"""Immutable pinned ZIP backup. No writes during PR checks."""
import argparse,json,os,re,tempfile
from pathlib import Path
import pubmed_incremental as p
MANIFEST=Path(__file__).with_name("pubmed_backup_manifest_26174.json")

def entries():
    a=json.loads(MANIFEST.read_text())
    p.require(len(a)==24 and len({e["id"] for e in a})==24,"manifest count")
    for e in a:
        p.require(set(e)=={"name","id","sha256"} and type(e["id"]) is int and e["id"]>0 and re.fullmatch(r"skku-[a-zA-Z0-9_]+-[0-9]+\.zip",e["name"]) and e["name"].endswith("-"+str(e["id"])+".zip") and re.fullmatch(r"[a-f0-9]{64}",e["sha256"]),"manifest entry")
    return a

def verify(path,e):
    with p.checked_zip(path,e["sha256"]) as z:
        p.require(bool(z.namelist()),"empty archive")
    return path.stat().st_size

def drive():
    import google.auth
    from googleapiclient.discovery import build
    raw=os.environ.get("SKKU_DRIVE_BACKUP_CREDENTIALS_JSON")
    folder=os.environ.get("SKKU_DRIVE_BACKUP_FOLDER_ID")
    p.require(bool(raw and folder),"BLOCKED_CONFIG")
    p.require(re.fullmatch(r"[A-Za-z0-9_-]{10,200}",folder),"folder ID")
    creds,_=google.auth.load_credentials_from_dict(json.loads(raw),scopes=["https://www.googleapis.com/auth/drive.file"])
    api=build("drive","v3",credentials=creds,cache_discovery=False)
    meta=api.files().get(fileId=folder,fields="id,mimeType,trashed,capabilities(canAddChildren)",supportsAllDrives=True).execute()
    p.require(meta["mimeType"]=="application/vnd.google-apps.folder" and not meta.get("trashed") and meta.get("capabilities",{}).get("canAddChildren"),"folder not writable")
    return api,folder

def upload(api,folder,path,e):
    from googleapiclient.http import MediaFileUpload,MediaIoBaseDownload
    q=f"'{folder}' in parents and trashed=false and name='{e['name']}'"
    matches=[];token=None
    while True:
        page=api.files().list(q=q,fields="nextPageToken,files(id,name,size)",pageToken=token,supportsAllDrives=True,includeItemsFromAllDrives=True).execute()
        matches.extend(page.get("files",[]));token=page.get("nextPageToken")
        if not token:break
    p.require(len(matches)<=1,"ambiguous existing file")
    if matches:f=matches[0]
    else:
        f=api.files().create(body={"name":e["name"],"parents":[folder],"appProperties":{"artifact_id":str(e["id"]),"sha256":e["sha256"]}},media_body=MediaFileUpload(str(path),mimetype="application/zip",resumable=True,chunksize=8*1024*1024),fields="id,name,size",supportsAllDrives=True).execute(num_retries=3)
    p.require(f.get("name")==e["name"] and int(f.get("size",-1))==path.stat().st_size,"Drive metadata mismatch")
    with tempfile.TemporaryDirectory() as tmp:
        dest=Path(tmp)/"readback.zip"
        with dest.open("xb") as out:
            reader=MediaIoBaseDownload(out,api.files().get_media(fileId=f["id"],supportsAllDrives=True))
            done=False
            while not done:_,done=reader.next_chunk(num_retries=3)
        verify(dest,e)

def run(repo,out,write=False):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    report={"status":"HOLD","drive_verified":False,"production_promoted":False,"archives":[]}
    try:
        a=entries()
        api,folder=drive() if write else (None,None)
        with tempfile.TemporaryDirectory() as tmp:
            for e in a:
                path=Path(tmp)/e["name"]
                p.download(repo,e["id"],e["sha256"],path)
                size=verify(path,e)
                if write:upload(api,folder,path,e)
                report["archives"].append({"artifact_id":e["id"],"sha256":e["sha256"],"bytes":size,"drive_readback_verified":write})
                path.unlink()
        report.update(status="DRIVE_BACKUP_READBACK_VERIFIED" if write else "ARCHIVE_PREFLIGHT_VERIFIED",drive_verified=write)
    except Exception as exc:
        report["error_type"]=type(exc).__name__
    (out/"report.json").write_text(json.dumps(report,indent=2,sort_keys=True))
    print(json.dumps({"status":report["status"],"archive_count":len(report["archives"]),"drive_verified":report["drive_verified"],"error_type":report.get("error_type")}))
    return report["status"]!="HOLD"

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--repo",required=True);a.add_argument("--out",required=True);a.add_argument("--write",action="store_true")
    args=a.parse_args();raise SystemExit(0 if run(args.repo,args.out,args.write) else 1)
