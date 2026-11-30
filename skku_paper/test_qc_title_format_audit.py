import unittest
from qc_title_format_audit import equivalent
class TitleFormatTests(unittest.TestCase):
    def test_presentation(self):
        self.assertTrue(equivalent('Amanita spissacea in vitro.', ' <i>Amanita spissacea</i>\n <em>in vitro</em>'))
        self.assertTrue(equivalent('A & B.', 'A &amp; B'))
    def test_meaning_preserved(self):
        self.assertFalse(equivalent('Gene A increases survival','Gene A decreases survival'))
        self.assertFalse(equivalent('H2O','H<sub>2</sub>O'))
        self.assertFalse(equivalent('A-B','AB'))
        self.assertFalse(equivalent('A','<script>A</script>'))
        self.assertFalse(equivalent('',''))
