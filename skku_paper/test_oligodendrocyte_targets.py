import unittest,hashlib
from oligodendrocyte_targets import CELLS,summarize,verify_raw
from endothelial_targets import GENES,ALIASES
class OligodendrocyteTests(unittest.TestCase):
    def reports(self):
        return {c:{"targets":[{"gene":g,"approved_symbol":ALIASES.get(g,g),"ensembl":"ENSG%011d"%i,"matches":[],"status":"NOT_FOUND_IN_TOP_FILE"} for i,g in enumerate(GENES,1)]} for c in CELLS}
    def test_wrong_cell_set(self):
        r=self.reports();del r["OD"]
        with self.assertRaises(ValueError): summarize(r)
    def test_mapping_drift(self):
        r=self.reports();r["OD"]["targets"][0]["ensembl"]="ENSG99999999999"
        with self.assertRaises(ValueError): summarize(r)
    def test_raw_digest(self):
        b=b"x";f={"bytes":1,"md5":hashlib.md5(b).hexdigest()}
        verify_raw(b,f,hashlib.sha256(b).hexdigest())
        with self.assertRaises(ValueError): verify_raw(b,f,"0"*64)
    def test_no_hits(self):
        self.assertEqual(summarize(self.reports())["summary"]["unique_strict"],0)
    def test_distinct_gene_count(self):
        r=self.reports()
        hit={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"qval":.01,"fixed_p":1e-10,"descriptive_f":20}
        for c in CELLS:
            r[c]["targets"][0].update(matches=[hit],status="TOP_ASSOC_PRESENT")
        s=summarize(r)["summary"]
        self.assertEqual(s["unique_strict"],1)
        self.assertEqual(sum(s["strict"].values()),4)
        self.assertEqual(s["all_q"],1)
