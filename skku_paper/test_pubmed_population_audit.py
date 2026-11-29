import datetime as dt
import json
import unittest
from pubmed_population_audit import query, parse

class PubMedPopulationTests(unittest.TestCase):
    def test_query_scope(self):
        q=query(dt.date(2020,1,1),dt.date(2020,12,31))
        self.assertIn('"Sungkyunkwan University"[Affiliation]',q)
        self.assertIn('"2020/12/31"[Date - Publication]',q)
        self.assertNotIn("Samsung",q)
    def test_valid(self):
        self.assertEqual(parse(json.dumps({"esearchresult":{"count":"23","querytranslation":"test"}})),(23,"test"))
    def test_warning(self):
        with self.assertRaises(ValueError):
            parse(json.dumps({"esearchresult":{"count":"0","querytranslation":"test","warninglist":{"phrasesignored":["x"]}}}))
    def test_api_error(self):
        with self.assertRaises(ValueError):
            parse('{"error":"failure"}')
    def test_negative(self):
        with self.assertRaises(ValueError):
            parse('{"esearchresult":{"count":"-1","querytranslation":"x"}}')
