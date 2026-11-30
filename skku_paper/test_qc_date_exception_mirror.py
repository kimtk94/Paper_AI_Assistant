import unittest
from qc_date_exception_mirror import equivalent,mirror
import json
class ExceptionMirrorTests(unittest.TestCase):
    def test_format(self):
        self.assertTrue(equivalent('A <i>species</i> , in vitro.', 'A species, in vitro'))
        self.assertFalse(equivalent('A<sub>2</sub>', 'A2'))
        self.assertFalse(equivalent('A increases survival','A decreases survival'))
    def test_mirror(self):
        row={'pmid':'123','doi':'10.1234/x','title':'A species'}
        r={'source':'MED','pmid':'123','doi':'10.1234/x','title':'A species'}
        raw=lambda x:json.dumps({'resultList':{'result':x}}).encode()
        self.assertEqual(mirror(row,200,raw([r]),['Different'])['mirror_status'],'MIRROR_DOI_TITLE_AGREES_WITH_PUBMED')
        self.assertFalse(mirror(row,200,raw([r]),['Different'])['mirror_publisher_title_equivalent'])
        self.assertEqual(mirror(row,200,raw([r,r]),[])['mirror_status'],'HOLD_MULTIPLE_MED_RECORDS')
        self.assertEqual(mirror(row,200,raw([{**r,'doi':'10.1234/y'}]),[])['mirror_status'],'MIRROR_IDENTIFIER_OR_TITLE_CONFLICT')
