import unittest
from eda.models import MODELS
from eda.spec import clean,ValidationError
from eda.upgrade053 import registry as r,assistant as a
from eda.upgrade053.unified import admissions,cumulative_admissions
class Upgrade053(unittest.TestCase):
    def test_all_admitted(self):
        self.assertEqual(len(admissions()),6);self.assertEqual(len(cumulative_admissions()),382)
        for f,(fn,stress,_) in r.D.items():
            for p in (MODELS[f].parameters(),stress):
                with self.subTest(f=f):self.assertTrue(r.certify(f,p,clean(fn(**p))))
    def test_rtl_width_operator(self):
        for w in (1,3,6):
            for op in ('ADD','AND','XOR'):
                p=dict(module='testw',width=w,operator=op);o=clean(a.rtl(**p));self.assertTrue(r.certify('D20-F02',p,o));o['truth_table_sha256']='0'*64;self.assertFalse(r.certify('D20-F02',p,o))
    def test_policy_fail_closed(self):
        self.assertFalse(a.approval('approved','a','b',True)['metrics']['allowed'])
        self.assertFalse(a.approval('approved','','',True)['metrics']['allowed'])
    def test_unreachable(self):
        p=dict(edges=[['a','b'],['c','d']],source='a',target='d');self.assertTrue(r.certify('D20-F06',p,clean(a.graph(**p))))
