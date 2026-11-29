import unittest
from inhibitory_targets import CELLS,summarize,replay_prior,candidate_rows
from endothelial_targets import GENES,ALIASES
class InhibitoryTests(unittest.TestCase):
    def reports(self):
        return {c:{"targets":[{"gene":g,"approved_symbol":ALIASES.get(g,g),"ensembl":"ENSG%011d"%i,"matches":[],"status":"NOT_FOUND_IN_TOP_FILE"} for i,g in enumerate(GENES,1)]} for c in CELLS}
    def test_seven_cells(self):
        d=summarize(self.reports(),CELLS)
        self.assertEqual(len(d["summary"]["pairwise_q"]),21)
        self.assertEqual(CELLS[-1],"IN")
        self.assertEqual(candidate_rows(d),[])
    def test_missing_inh(self):
        r=self.reports();del r["IN"]
        with self.assertRaises(ValueError): summarize(r,CELLS)
    def test_archive_guard(self):
        with self.assertRaises(ValueError): replay_prior(b"{}",b"bad",{})
    def test_candidate_export(self):
        r=self.reports()
        h={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"se":.02,"qval":.01,"fixed_p":1e-10,"descriptive_f":100}
        r["IN"]["targets"][0].update(matches=[h],status="TOP_ASSOC_PRESENT")
        d=summarize(r,CELLS); rows=candidate_rows(d)
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]["status"],"SCREEN_ONLY")
        self.assertEqual(rows[0]["cell"],"IN")
        self.assertEqual(rows[0]["effect_allele"],"G")
    def test_q_only_not_exported(self):
        r=self.reports()
        h={"feature":"ENSG00000000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2,"se":.04,"qval":.01,"fixed_p":1e-5,"descriptive_f":25}
        r["IN"]["targets"][0].update(matches=[h],status="TOP_ASSOC_PRESENT")
        self.assertEqual(candidate_rows(summarize(r,CELLS)),[])
