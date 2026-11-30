import unittest
from qc_missing_doi import candidates,mirror_dois,decide
class MissingDOI(unittest.TestCase):
    def test_strict(self):
        r={"title":"Example title.","journal":"Example journal","canonical_year":"2024","authors":[{"last_name":"Kim"}]}
        m={"DOI":"10.1234/A","title":["Example title"],"container-title":["Example journal"],"author":[{"family":"Kim"}],"issued":{"date-parts":[[2024]]}}
        self.assertEqual(candidates(r,[m]),["10.1234/a"])
        self.assertEqual(candidates(r,[dict(m,author=[{"family":"Lee"}])]),[])
        self.assertEqual(candidates(r,[dict(m,issued={"date-parts":[[2023]]})]),[])
        self.assertEqual(candidates(r,[dict(m,**{"container-title":["Other"]})]),[])
    def test_mirror(self):
        r={"pmid":"42","title":"Example title"}
        m={"source":"MED","pmid":"42","title":"Example title","doi":"10.1234/a"}
        self.assertEqual(mirror_dois(r,[m]),["10.1234/a"])
        self.assertEqual(mirror_dois(r,[dict(m,pmid="43")]),[])
    def test_collision(self):
        self.assertEqual(decide(["10.1234/a"],[],{"10.1234/a"}),"HOLD_EXISTING_DOI")
        self.assertEqual(decide(["10.1234/a"],["10.1234/b"],set()),"HOLD_SOURCE_CONFLICT")
        self.assertEqual(decide([],["10.1234/a"],set()),"HOLD_NO_PUBLISHER_MATCH")
        self.assertEqual(decide(["10.1234/a"],["10.1234/a"],set()),"DOI_RECOVERY_CANDIDATE_DUAL_SOURCE")
