import json,unittest
from astrocyte_targets import source_file,summarize,unpack,CELLS
from endothelial_targets import GENES,ALIASES
class AstrocyteTests(unittest.TestCase):
    def reports(self):
        return {c:{"targets":[{"gene":g,"approved_symbol":ALIASES.get(g,g),"ensembl":"ENSG%011d"%i,"matches":[],"status":"NOT_FOUND_IN_TOP_FILE"} for i,g in enumerate(GENES,1)]} for c in CELLS}
    def test_exact_major_cell(self):
        d={"id":14908182,"files":[{"key":n,"size":12,"checksum":"md5:"+"a"*32} for n in ("Ast_eqtl_top_assoc.tsv.gz","Ast1_eqtl_top_assoc.tsv.gz")]}
        self.assertEqual(source_file(json.dumps(d),"Ast")["name"],"Ast_eqtl_top_assoc.tsv.gz")
    def test_missing_major_cell(self):
        d={"id":14908182,"files":[{"key":"Ast1_eqtl_top_assoc.tsv.gz","size":12,"checksum":"md5:"+"a"*32}]}
        with self.assertRaises(ValueError): source_file(json.dumps(d),"Ast")
    def test_bad_archive(self):
        with self.assertRaises(ValueError): unpack(b"wrong","0"*64,"report.json")
    def test_no_hits(self):
        self.assertEqual(summarize(self.reports())["summary"]["any_q"],0)
    def test_mapping_drift(self):
        r=self.reports();r["Ast"]["targets"][0]["ensembl"]="ENSG99999999999"
        with self.assertRaises(ValueError): summarize(r)
    def test_strict_separate_from_q(self):
        r=self.reports()
        hit={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"qval":.01,"fixed_p":.001,"descriptive_f":12}
        for c in CELLS:
            r[c]["targets"][0].update(matches=[hit],status="TOP_ASSOC_PRESENT")
        d=summarize(r)["summary"]
        self.assertEqual(d["all_q"],1)
        self.assertEqual(d["strict"],dict.fromkeys(CELLS,0))
