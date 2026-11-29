import gzip,unittest
from endothelial_targets import GENES,ALIASES,map_genes,scan
class EndothelialTests(unittest.TestCase):
    def setUp(self):
        self.mapping={s:"ENSG%011d"%i for i,s in enumerate(GENES,1)}
        self.mapping["IL6RA"]="ENSG00000160712"
        self.header="feature\tvariant_id\tchr\tpos\tref\talt\tAllele\tfixed_beta\tfixed_sd\tFixed_P\tRandom_P\tqval\n"
        self.row=self.mapping["ABO"]+".1\trs1\t9\t100\tA\tG\tG\t0.2\t0.1\t0.045\t0.05\t0.1\n"
    def test_exact_version_mapping(self):
        r=scan(gzip.compress((self.header+self.row).encode()),self.mapping)
        self.assertEqual(r["targets"][0]["status"],"TOP_ASSOC_PRESENT")
        self.assertEqual(r["targets"][0]["matches"][0]["descriptive_f"],4)
        self.assertEqual(r["targets"][1]["status"],"NOT_FOUND_IN_TOP_FILE")
    def test_wrong_allele(self):
        with self.assertRaises(ValueError): scan(gzip.compress((self.header+self.row.replace("\tG\t0.2","\tT\t0.2")).encode()),self.mapping)
    def test_hgnc_missing(self):
        with self.assertRaises(ValueError): map_genes(b"symbol\tstatus\tensembl_gene_id\n")
    def test_hgnc_complete(self):
        data="symbol\tstatus\tensembl_gene_id\n"+"".join(f"{ALIASES.get(s,s)}\tApproved\t{e}\n" for s,e in self.mapping.items())
        self.assertEqual(map_genes(data.encode()),self.mapping)
