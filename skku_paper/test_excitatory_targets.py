import unittest
from excitatory_targets import CELLS,replay_prior,summarize
from endothelial_targets import GENES,ALIASES
class ExcitatoryTests(unittest.TestCase):
    def reports(self):
        return {c:{"targets":[{"gene":g,"approved_symbol":ALIASES.get(g,g),"ensembl":"ENSG%011d"%i,"matches":[],"status":"NOT_FOUND_IN_TOP_FILE"} for i,g in enumerate(GENES,1)]} for c in CELLS}
    def test_six_cell_coverage(self):
        s=summarize(self.reports(),CELLS)["summary"]
        self.assertEqual(len(s["pairwise_q"]),15)
        self.assertEqual(s["q"]["Ext"],0)
    def test_missing_ext(self):
        r=self.reports();del r["Ext"]
        with self.assertRaises(ValueError): summarize(r,CELLS)
    def test_bad_prior_archive(self):
        with self.assertRaises(ValueError): replay_prior(b"{}",b"bad",{})
    def test_mapping_drift(self):
        r=self.reports();r["Ext"]["targets"][0]["ensembl"]="ENSG99999999999"
        with self.assertRaises(ValueError): summarize(r,CELLS)
