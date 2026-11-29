import unittest
from opc_targets import CELLS,summarize
from endothelial_targets import GENES,ALIASES
class OPCTests(unittest.TestCase):
    def reports(self):
        return {c:{"targets":[{"gene":g,"approved_symbol":ALIASES.get(g,g),"ensembl":"ENSG%011d"%i,"matches":[],"status":"NOT_FOUND_IN_TOP_FILE"} for i,g in enumerate(GENES,1)]} for c in CELLS}
    def test_missing_cell(self):
        r=self.reports();del r["OPC"]
        with self.assertRaises(ValueError): summarize(r)
    def test_no_hits(self):
        s=summarize(self.reports())["summary"]
        self.assertEqual(s["any_q"],0)
        self.assertEqual(len(s["pairwise_q"]),10)
    def test_mapping_drift(self):
        r=self.reports();r["OPC"]["targets"][0]["ensembl"]="ENSG99999999999"
        with self.assertRaises(ValueError): summarize(r)
    def test_same_variant_opposite_direction(self):
        r=self.reports()
        hit={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"qval":.01,"fixed_p":1e-10,"descriptive_f":20}
        r["MG"]["targets"][0].update(matches=[hit],status="TOP_ASSOC_PRESENT")
        r["OPC"]["targets"][0].update(matches=[dict(hit,beta=-.2)],status="TOP_ASSOC_PRESENT")
        d=summarize(r)
        self.assertEqual(d["targets"][0]["direction"]["MG_OPC"],"OPPOSITE_SIGN")
        self.assertEqual(d["summary"]["unique_strict"],1)
        self.assertEqual(sum(d["summary"]["strict"].values()),2)
    def test_no_claim_from_q_only(self):
        r=self.reports()
        hit={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"qval":.01,"fixed_p":.001,"descriptive_f":20}
        r["OPC"]["targets"][0].update(matches=[hit],status="TOP_ASSOC_PRESENT")
        s=summarize(r)["summary"]
        self.assertEqual(s["q"]["OPC"],1)
        self.assertEqual(s["strict"]["OPC"],0)
