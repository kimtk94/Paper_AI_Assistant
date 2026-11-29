import unittest
from microglia_targets import same_variant_direction,load_end,index
class MicrogliaTests(unittest.TestCase):
    def setUp(self):
        self.a={"feature":"ENSG000001.1","variant":"rs1","chr":"chr1","pos":100,"ref":"A","alt":"G","effect_allele":"G","beta":.2}
    def test_same(self):
        self.assertEqual(same_variant_direction(self.a,dict(self.a)),"SAME_SIGN")
    def test_flip(self):
        self.assertEqual(same_variant_direction(self.a,dict(self.a,effect_allele="A",beta=-.2)),"SAME_SIGN")
    def test_different(self):
        self.assertEqual(same_variant_direction(self.a,dict(self.a,variant="rs2")),"NOT_COMPARABLE_DIFFERENT_TOP_VARIANT_OR_FEATURE")
    def test_missing(self):
        self.assertEqual(same_variant_direction(self.a,None),"NOT_COMPARABLE_MISSING_HIT")
    def test_bad_allele(self):
        with self.assertRaises(ValueError): same_variant_direction(self.a,dict(self.a,effect_allele="T"))
    def test_archive_hash(self):
        with self.assertRaises(ValueError): load_end(b"wrong")
    def test_target_list_drift(self):
        with self.assertRaises(ValueError): index({"targets":[]})
