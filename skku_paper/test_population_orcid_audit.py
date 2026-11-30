import unittest
from population_orcid_audit import orcid,name_key
class OrcidAuditTests(unittest.TestCase):
    def test_checksum(self):
        self.assertEqual(orcid('https://orcid.org/0000-0002-1825-0097'),'0000-0002-1825-0097')
        self.assertIsNone(orcid('0000-0002-1825-0098'))
        self.assertIsNone(orcid('not an identifier'))
    def test_conservative_names(self):
        self.assertEqual(name_key({'last_name':' Kim ','fore_name':' A  B '}),('kim','a b'))
        self.assertNotEqual(name_key({'last_name':'Kim','fore_name':'A B'}),name_key({'last_name':'Kim','fore_name':'AB'}))
