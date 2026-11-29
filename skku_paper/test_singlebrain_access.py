import gzip,json,unittest
from singlebrain_access import inventory,sample_header
class AccessTests(unittest.TestCase):
    def test_valid_inventory(self):
        d={"id":14908182,"files":[{"key":"top.tsv.gz","size":10,"checksum":"md5:"+"a"*32}]}
        self.assertEqual(inventory(14908182,json.dumps(d))["files"][0]["bytes"],10)
    def test_wrong_record(self):
        with self.assertRaises(ValueError): inventory(1,'{"id":2}')
    def test_bad_checksum(self):
        with self.assertRaises(ValueError): inventory(1,json.dumps({"id":1,"files":[{"key":"x","size":5,"checksum":"md5:bad"}]}))
    def test_header_only_gate(self):
        r=sample_header(gzip.compress(b"gene\\tvariant\\nbad\\tx\\n".replace(b"\\t",b"\t").replace(b"\\n",b"\n")),"top.tsv.gz")
        self.assertFalse(r["full_locus_available"])
        self.assertEqual(r["genome_build"],"NOT_VERIFIED")
    def test_malformed_rows(self):
        with self.assertRaises(ValueError): sample_header(b"a\tb\nx\n","top.tsv")
    def test_nested_publisher_key(self):
        k="RajLabMSSM/mmQTL-pipeline-publication_v2.0.zip"
        d={"id":18332620,"files":[{"key":k,"size":10,"checksum":"md5:"+"a"*32}]}
        self.assertEqual(inventory(18332620,json.dumps(d))["files"][0]["name"],k)
        d["files"][0]["key"]="../bad.zip"
        with self.assertRaises(ValueError): inventory(18332620,json.dumps(d))
