import unittest
from date_policy_sensitivity import channel
from publication_date_qc import parse_date
class ChannelTests(unittest.TestCase):
    def test_missing(self):
        self.assertEqual(channel([]),("MISSING",None))
        self.assertEqual(channel([None]),("UNPARSED_OR_MULTIPLE",None))
    def test_scope(self):
        a=parse_date({"year":"2020","month":"Jan"})
        b=parse_date({"year":"2019","month":"Dec"})
        self.assertEqual(channel([a])[0],"WITHIN")
        self.assertEqual(channel([b])[0],"BEFORE")
        self.assertEqual(channel([a,b])[0],"UNPARSED_OR_MULTIPLE")
    def test_partial_year(self):
        self.assertEqual(channel([parse_date({"year":"2026"})])[0],"BOUNDARY")
