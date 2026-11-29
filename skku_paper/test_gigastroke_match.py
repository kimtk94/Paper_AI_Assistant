import unittest
from gigastroke_match import columns,select,discover
class GigaTests(unittest.TestCase):
    def setUp(self):
        self.cols=columns("hm_chrom\thm_pos\thm_rsid\thm_effect_allele\thm_other_allele\thm_beta\tstandard_error\tp_value")
        self.c={"chr":"chr1","pos":12,"variant":"rs1","ref":"A","alt":"G","effect_allele":"G"}
        self.row=["1","12","rs1","A","G",".2",".1",".05"]
    def test_flip(self):
        self.assertEqual(select(self.c,[self.row],self.cols)["outcome_beta_aligned"],-.2)
    def test_duplicate(self):
        self.assertEqual(select(self.c,[self.row,self.row],self.cols)["status"],"AMBIGUOUS_MATCH")
    def test_wrong_id(self):
        r=self.row.copy();r[2]="rs2"
        self.assertEqual(select(self.c,[r],self.cols)["status"],"NO_EXACT_MATCH")
    def test_palindrome(self):
        c=dict(self.c,alt="T",effect_allele="T");r=self.row.copy();r[4]="T"
        self.assertEqual(select(c,[r],self.cols)["status"],"PALINDROMIC_HOLD")
    def test_inventory(self):
        f="GCST90104540.h.tsv.gz"
        html="".join('<a href="'+n+'">x</a>' for n in (f,f+".tbi",f+"-meta.yaml"))
        self.assertEqual(discover(html.encode()),(f,f+"-meta.yaml"))
