import unittest
from department_label_pilot import classify,load_registry
class LabelTests(unittest.TestCase):
    def test_scope(self):
        _,_,labels=load_registry()
        self.assertEqual(classify('Department of Digital Health, Sungkyunkwan University',labels)[0],'EXACT_LABEL_CANDIDATE')
        self.assertEqual(classify('Digital Health, Sungkyunkwan University',labels)[0],'UNMATCHED')
        self.assertEqual(classify('Department of Digital Health, Samsung Medical Center',labels)[0],'NO_EXPLICIT_SKKU')
        self.assertEqual(classify('Department of Digital Health, Department of Radiology, Sungkyunkwan University',labels)[0],'MULTIPLE_LABEL_HOLD')
        self.assertEqual(classify('Department of Clinical Chemistry, Sungkyunkwan University',labels)[0],'UNMATCHED')
