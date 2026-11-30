"""Exploratory allele-specific phased reference LD, never matched-cohort LD."""
import argparse, collections, csv, hashlib, io, json, pathlib, urllib.request

ROOT="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/"
VCF=ROOT+"data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr9.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
PANEL=ROOT+"release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
TARGETS=[(133262454,"rs673578","T","G"),(133281464,"rs557317","A","C")]
POPS=("CEU","GBR","CHB","JPT","CHS","KHV","CDX")
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(raw): return hashlib.sha256(raw).hexdigest()
def stats(pairs):
    counts=[sum(p==(a,b) for p in pairs) for a,b in [(0,0),(0,1),(1,0),(1,1)]]
    n=sum(counts)
    result=dict(n_haplotypes=n,counts_00_01_10_11=counts)
    if n<40: return dict(result,status="HOLD_SMALL_N")
    x=(counts[2]+counts[3])/n
    y=(counts[1]+counts[3])/n
    d=counts[3]/n-x*y
    if not 0<x<1 or not 0<y<1: return dict(result,status="HOLD_MONOMORPHIC",af_x=x,af_y=y)
    denom=min(x*(1-y),(1-x)*y) if d>=0 else min(x*y,(1-x)*(1-y))
    return dict(result,status="REFERENCE_LD_REPORTED",af_x=x,af_y=y,D=d,r2=d*d/(x*(1-x)*y*(1-y)),D_prime=d/denom)
def encode(gt,alt_idx,mode):
    if gt is None or len(gt)!=2 or any(a is None or a<0 for a in gt): return None
    if mode=="ref_target_only" and any(a not in (0,alt_idx) for a in gt): return None
    return tuple(int(a==alt_idx) for a in gt)
def selftest():
    require(abs(stats([(0,0),(1,1)]*30)["r2"]-1)<1e-12,"perfect positive")
    require(abs(stats([(0,1),(1,0)]*30)["D_prime"]+1)<1e-12,"perfect negative")
    require(stats([(0,0),(0,1),(1,0),(1,1)]*20)["r2"]==0,"zero LD")
    require(stats([(0,0)]*50)["status"]=="HOLD_MONOMORPHIC","monomorphic")
    require(stats([(0,0)])["status"]=="HOLD_SMALL_N","small N")
    require(encode((1,3),3,"ref_target_only") is None,"other ALT excluded")
    require(encode((1,3),3,"target_vs_rest")== (0,1),"other ALT sensitivity")
    require(encode((0,None),3,"target_vs_rest") is None,"missing")
    print("8 synthetic checks PASS",flush=True)
def run(report):
    import pysam
    with urllib.request.urlopen(PANEL,timeout=30) as r:
        require(r.status==200,"panel HTTP")
        raw=r.read(1000001)
    require(0<len(raw)<=1000000,"panel size")
    rows=list(csv.DictReader(io.StringIO(raw.decode()),delimiter="\t"))
    ids={r["sample"]:r["pop"] for r in rows}
    require(len(rows)==len(ids)==2504,"phase3 panel sample count")
    report["panel_sha256"]=sha(raw)
    report["pysam_version"]=pysam.__version__
    with pysam.VariantFile(VCF) as v:
        header=str(v.header)
        report["header_sha256"]=sha(header.encode())
        assembly_lines=[line for line in header.splitlines() if line.startswith(("##reference=","##assembly=","##contig=<ID=chr9,","##contig=<ID=9,"))]
        chrom="chr9" if "chr9" in v.header.contigs else "9"
        chrom_length=v.header.contigs[chrom].length
        report["assembly_evidence"]=dict(header_lines=assembly_lines,chr9_length=chrom_length,header_sample_count=len(v.header.samples),phase3_overlap=len(set(ids)&set(v.header.samples)),official_release="https://www.internationalgenome.org/faq/are-the-variant-calls-in-igsr-phased/",exact_file_catalog="https://filer2.niagads.org/browse_faceted_with_search.php?count=50&dataSource%5B%5D=1k_genome_phase3&genomeBuild%5B%5D=hg38&start=200",status="HOLD")
        explicit=" ".join(assembly_lines).lower()
        require(not any(x in explicit for x in ("grch37","hg19","hs37","b37")),"conflicting assembly metadata")
        require(chrom_length==138394717,"GRCh38 chr9 length")
        require(len(v.header.samples)==3202,"phased panel count")
        require(set(ids)<=set(v.header.samples),"all original unrelated samples must be present")
        # The exact release file is independently catalogued as hg38; the
        # chr9 length and both exact variant identities must also agree.
        report["assembly_evidence"]["status"]="SOURCE_AND_CONTIG_MATCH_PENDING_VARIANTS"
        report["assembly_evidence"]["explicit_grch38_header"]=any(x in explicit for x in ("grch38","hg38","hs38","assembly38"))
        recs=[];indices=[]
        report["locus_diagnostics"]={}
        report["rsid_crosswalk"]={}
        report["site_filter_pass_verified"]=False
        for pos,rs,ref,alt in TARGETS:
            url="https://rest.ensembl.org/variation/human/"+rs
            req=urllib.request.Request(url,headers={"Accept":"application/json","Content-Type":"application/json"})
            with urllib.request.urlopen(req,timeout=25) as response:
                require(response.status==200,"Ensembl HTTP")
                raw_ref=response.read(1000001)
            require(0<len(raw_ref)<=1000000,"Ensembl response size")
            obj=json.loads(raw_ref)
            require(obj.get("name")==rs,"Ensembl rsID")
            matches=[m for m in obj["mappings"] if m.get("assembly_name")=="GRCh38" and m.get("seq_region_name")=="9" and m.get("start")==m.get("end")==pos and m.get("strand")==1 and m.get("allele_string","").split("/")[0]==ref and alt in m.get("allele_string","").split("/")[1:]]
            require(len(matches)==1,"Ensembl unique primary mapping "+rs)
            report["rsid_crosswalk"][rs]=dict(url=url,sha256=sha(raw_ref),mapping=matches[0])
        locus_records={}
        for pos,rs,ref,alt in TARGETS:
            records=[]
            for r in v.fetch(chrom,pos-1,pos):
                if r.pos!=pos: continue
                require(len(records)<100,"locus diagnostic record cap")
                records.append(r)
            locus_records[rs]=records
            report["locus_diagnostics"][rs]=dict(
                expected=dict(chrom=chrom,pos=pos,rsid=rs,ref=ref,target_alt=alt),
                exact_position_records=len(records),
                records=[dict(chrom=r.chrom,pos=r.pos,id=r.id,ref=r.ref,alts=list(r.alts or ()),filters=list(r.filter.keys()),format_keys=list(r.format.keys())) for r in records])
        for pos,rs,ref,alt in TARGETS:
            all_at=[r for r in locus_records[rs] if r.ref==ref and any(len(a)==1 and a in "ACGT" for a in (r.alts or ()))]
            expected_id=f"9:{pos}:{ref}:{alt}"
            hits=[r for r in all_at if alt in (r.alts or ()) and ((r.id or "")==expected_id or rs in (r.id or "").split(";"))]
            report["locus_diagnostics"][rs].update(ref_snv_records=len(all_at),strict_hits=len(hits))
            require(len(all_at)==len(hits)==1,"ambiguous/missing SNP record "+rs)
            rec=hits[0]
            filters=list(rec.filter.keys())
            require(filters in ([],["PASS"]),"explicit failed filter "+rs)
            report["locus_diagnostics"][rs]["site_filter_status"]="PASS" if filters==["PASS"] else "NOT_RECORDED"
            require(all(len(a)==1 and a in "ACGT" for a in rec.alts),"non-SNV "+rs)
            recs.append(rec);indices.append(rec.alts.index(alt)+1)
            report["variants"].append(dict(rsid=rs,pos=pos,ref=ref,alts=list(rec.alts),target_alt=alt,record_sha256=sha(str(rec).encode())))
        report["assembly_evidence"]["status"]="SOURCE_CONTIG_AND_VARIANTS_MATCH"
        report["site_filter_pass_verified"]=all(d.get("site_filter_status")=="PASS" for d in report["locus_diagnostics"].values())
        report["multiallelic_scope"]="Only emitted VCF alleles can be distinguished; absence of additional ALT in this panel does not prove absence in original calls."
        report["reference_panel_only"]=True
        for pop in POPS:
            members=[s for s,p in ids.items() if p==pop]
            require(len(members)>0,"empty population")
            modes={}
            for mode in ("ref_target_only","target_vs_rest"):
                pairs=[];excluded=collections.Counter()
                for s in members:
                    a,b=(r.samples[s] for r in recs)
                    g1,g2=a.get("GT"),b.get("GT")
                    if not a.phased or not b.phased:
                        excluded["unphased_or_missing"]+=1;continue
                    if a.get("PS")!=b.get("PS") and (a.get("PS") is not None or b.get("PS") is not None):
                        excluded["phase_set_mismatch"]+=1;continue
                    if any(g is not None and any(x is not None and x>=len(r.alleles) for x in g) for g,r in zip((g1,g2),recs)):
                        raise ValueError("out-of-range GT")
                    x,y=encode(g1,indices[0],mode),encode(g2,indices[1],mode)
                    if x is None or y is None:
                        excluded["missing_or_other_ALT"]+=1;continue
                    pairs.extend(zip(x,y))
                n_included=len(pairs)//2
                result=stats(pairs)
                if n_included/len(members)<0.95:
                    result["status"]="HOLD_LOW_CALL_RATE"
                modes[mode]=dict(result,n_panel=len(members),n_included=n_included,call_rate=n_included/len(members),excluded=dict(excluded))
            report["populations"][pop]=modes
    report["status"]="EXPLORATORY_REFERENCE_LD_COMPLETE" if len(report["populations"])==len(POPS) and all(m[mode]["status"]=="REFERENCE_LD_REPORTED" for m in report["populations"].values() for mode in ("ref_target_only","target_vs_rest")) else "HOLD_PARTIAL"
    report["scientific_gate"]="HOLD_SITE_FILTER_UNVERIFIED" if not report["site_filter_pass_verified"] else "HOLD_MATCHED_COHORT_AND_INDEPENDENCE_UNVERIFIED"
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=pathlib.Path,default=pathlib.Path("ld_allele_audit/report.json"));a=p.parse_args()
    selftest()
    if a.self_test: raise SystemExit(0)
    report=dict(status="HOLD",vcf=VCF,panel=PANEL,assembly="GRCh38",variants=[],populations={},matched_cohort_ld_verified=False,independent_instrument_verified=False,causal_claim=False,production_promoted=False,primary="exclude entire diploid sample if either locus has non-target ALT",sensitivity="target ALT vs all other alleles",source_pr=138)
    try: run(report)
    except Exception as e: report.update(status="HOLD_ERROR",error=type(e).__name__,detail=str(e)[:300])
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,allow_nan=False),flush=True)
    raise SystemExit(0 if report["status"]=="EXPLORATORY_REFERENCE_LD_COMPLETE" else 1)
