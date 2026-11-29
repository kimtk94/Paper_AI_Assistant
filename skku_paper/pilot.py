import argparse, datetime as dt, json, os, re, time, urllib.parse, urllib.request, urllib.error
from pathlib import Path
ID = "https://openalex.org/I848706"
ROR = "https://ror.org/04q78tk20"
def get(base, params=None):
    p = dict(params or {})
    key = os.getenv("OPENALEX_API_KEY") if urllib.parse.urlsplit(base).hostname == "api.openalex.org" else None
    headers = {"Authorization": "Bearer " + key} if key else {}
    url = base + ("?" + urllib.parse.urlencode(p) if p else "")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as r:
                result = json.load(r)
                if key and key in json.dumps(result, ensure_ascii=False):
                    raise RuntimeError("Credential unexpectedly echoed in API response; refusing to persist")
                return result
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise RuntimeError(f"HTTP {e.code} from {base}") from None
            time.sleep(min(60, int(e.headers.get("Retry-After", "5")) if e.headers.get("Retry-After","").isdigit() else 5))
        except (TimeoutError, urllib.error.URLError):
            if attempt == 2: raise RuntimeError(f"Network failure from {base}") from None
            time.sleep(5 * (attempt + 1))
def doi_norm(v):
    if not v: return None
    x = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)", "", v.strip(), flags=re.I).lower()
    return x if re.fullmatch(r"10\.\d{4,9}/\S+", x) else None
def direct(a):
    return any(i.get("id") == ID for i in a.get("institutions", []))
def normalize(w):
    authors = w.get("authorships") or []
    doi = doi_norm(w.get("doi"))
    return {"paper_id":w["id"],"doi":doi,"pmid":(w.get("ids") or {}).get("pmid"),"pmcid":(w.get("ids") or {}).get("pmcid"),"title":w.get("title"),"publication_date":w.get("publication_date"),"type":w.get("type"),"journal":((w.get("primary_location") or {}).get("source") or {}).get("display_name"),"cited_by_count":w.get("cited_by_count"),"open_access":w.get("open_access"),"authors":authors,"skku_author_ids":[a.get("author",{}).get("id") for a in authors if direct(a)],"affiliation_status":"OPENALEX_DIRECT_MATCH" if any(direct(a) for a in authors) else "NOT_VERIFIED","review_status":"METADATA_ONLY","source":"OpenAlex","retrieved_at":dt.datetime.now(dt.timezone.utc).isoformat(),"retracted":w.get("is_retracted"),"keywords":w.get("keywords"),"topics":w.get("topics")}
def write(path, data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding="utf-8")
def run(out, limit, end):
    out.mkdir(parents=True,exist_ok=False)
    inst=get("https://api.openalex.org/institutions/I848706")
    ror=get("https://api.ror.org/v2/organizations/04q78tk20")
    if inst.get("id")!=ID or inst.get("ror")!=ROR or ror.get("id")!=ROR or "skku.edu" not in ror.get("domains",[]): raise ValueError("Institution mismatch")
    write(out/"institution.json", {"openalex":inst,"ror":ror})
    f=f"institutions.id:I848706,from_publication_date:2020-01-01,to_publication_date:{end}"
    base="https://api.openalex.org/works"
    g=get(base,{"filter":f,"group_by":"publication_year","per_page":100})
    write(out/"population.json",g)
    page=get(base,{"filter":f,"sort":"publication_date:desc","per_page":limit})
    write(out/"raw_openalex.json",page)
    rows=[normalize(w) for w in page["results"]]
    if len(rows)!=min(limit,page["meta"]["count"]): raise ValueError("Incomplete pilot page")
    ids=[r["paper_id"] for r in rows]; dois=[r["doi"] for r in rows if r["doi"]]
    if len(set(ids))!=len(ids) or len(set(dois))!=len(dois): raise ValueError("Duplicate identifiers; inspect raw")
    if not all(r["affiliation_status"]=="OPENALEX_DIRECT_MATCH" for r in rows): raise ValueError("Affiliation mismatch")
    if sum(x["count"] for x in g["group_by"])!=page["meta"]["count"]: raise ValueError("Population changed between requests")
    with (out/"publications.jsonl").open("w",encoding="utf-8") as h:
        for row in rows: h.write(json.dumps(row,ensure_ascii=False)+"\n")
    summary={"population":page["meta"]["count"],"years":{x["key"]:x["count"] for x in g["group_by"]},"collected":len(rows),"doi_format_valid":len(dois),"openalex_affiliation_matched":len(rows),"independently_verified":0,"researcher_ids":len({a["author"]["id"] for w in rows for a in w["authors"] if a.get("author",{}).get("id")}),"end":end,"status":"PILOT_COMPLETE"}
    write(out/"summary.json",summary); print(json.dumps(summary))
if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("--out",type=Path,required=True); p.add_argument("--limit",type=int,default=10,choices=range(1,26)); p.add_argument("--end",default=dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).date().isoformat()); a=p.parse_args(); run(a.out,a.limit,a.end)

