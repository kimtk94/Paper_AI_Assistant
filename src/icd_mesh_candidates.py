"""Generate traceable ICD-to-MeSH lexical candidates, never validated mappings."""
import argparse
import collections
import gzip
import hashlib
import json
import re
import unicodedata
import xml.etree.ElementTree as ET
from pathlib import Path
from icd_literature_screen import download, json_write

URL="https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/xmlmesh/desc2026.gz"

def normalize(s):
    return " ".join(re.findall(r"[a-z0-9]+",unicodedata.normalize("NFKC",s).casefold()))

def index_mesh(file):
    terms=collections.defaultdict(dict)
    count=0
    with gzip.open(file,"rb") as source:
        for event,e in ET.iterparse(source,events=("end",)):
            if e.tag!="DescriptorRecord":
                continue
            uid=e.findtext("DescriptorUI")
            name=e.findtext("DescriptorName/String")
            trees=[x.text or "" for x in e.findall("TreeNumberList/TreeNumber")]
            if uid and name and any(t.startswith(("C","F03")) for t in trees):
                count+=1
                entry={"mesh_id":uid,"mesh_label":name,"trees":trees}
                for term in [name]+[x.text or "" for x in e.findall("ConceptList/Concept/TermList/Term/String")]:
                    key=normalize(term)
                    if key:
                        terms[key][uid]=entry
            e.clear()
    if count<1000:
        raise ValueError("Unexpected disease descriptor count")
    return terms,count

def match(row,index):
    label=row["label"]
    key=normalize(label)
    hits=sorted(index.get(key,{}).values(),key=lambda h:h["mesh_id"])
    status="unmatched"
    if row.get("non_disease_or_special"):
        status="non_disease_or_special"
    elif len(hits)>1:
        status="ambiguous"
    elif len(hits)==1:
        status="exact_lexical_candidate"
    # Do not silently widen mixed, unspecified, residual or composite categories.
    if status=="exact_lexical_candidate" and re.search(r"\b(other|unspecified|not elsewhere|multiple|and)\b",label,re.I):
        status="scope_review_required"
    return {"code":row["code"],"chapter":row["chapter"],"label":label,
            "status":status,"mesh_candidates":hits,"validated":False}

def run(args):
    manifest=json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    archive=Path(args.mesh)
    if not archive.exists():
        archive.parent.mkdir(parents=True,exist_ok=True)
        archive.write_bytes(download(URL,100_000_000))
    digest=hashlib.sha256(archive.read_bytes()).hexdigest()
    index,count=index_mesh(archive)
    mapped=[match(r,index) for r in manifest["rows"]]
    stats=collections.Counter(r["status"] for r in mapped)
    out=Path(args.output)
    json_write(out/"mesh_candidates.json",{"icd_sha256":manifest["source_sha256"],"mesh_source":URL,
        "mesh_sha256":digest,"mesh_year":2026,"rows":mapped})
    summary={"icd_categories":len(mapped),"mesh_disease_descriptors":count,
        "status_counts":dict(stats),"validated_codes":0}
    json_write(out/"mesh_summary.json",summary)
    print(json.dumps(summary))

def selftest():
    entry={"mesh_id":"D1","mesh_label":"Asthma","trees":["C08"]}
    index={"asthma":{"D1":entry},"other asthma":{"D1":entry},"ambiguous":{"D1":entry,"D2":{"mesh_id":"D2"}}}
    row={"code":"J45","chapter":"X","label":"Asthma","non_disease_or_special":False}
    assert match(row,index)["status"]=="exact_lexical_candidate"
    assert match(row|{"label":"Other asthma"},index)["status"]=="scope_review_required"
    assert match(row|{"label":"Ambiguous"},index)["status"]=="ambiguous"
    assert match(row|{"label":"Unknown"},index)["status"]=="unmatched"
    assert match(row|{"non_disease_or_special":True},index)["status"]=="non_disease_or_special"
    assert not match(row,index)["validated"]
    print("MeSH mapping offline selftest passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest");p.add_argument("--mesh");p.add_argument("--output")
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:selftest()
    else:
        if not all((a.manifest,a.mesh,a.output)):p.error("manifest, mesh and output required")
        run(a)
