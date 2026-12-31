import unittest,random
from eda.upgrade048 import registry as r,design as a
from eda.upgrade048.unified import admissions,catalog,cumulative_admissions
class Upgrade048(unittest.TestCase):
    def test_admissions(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_buffer_random(self):
        for k in range(2,10):
            for n in range(1,70):
                p=dict(sinks=n,max_fanout=k);self.assertTrue(r.certify('D07-F10',p,a.buffer_tree(**p)))
    def test_pattern_detour(self):
        p=r.D['D10-F09'][1];self.assertTrue(r.certify('D10-F09',p,a.pattern(**p)));self.assertEqual(a.pattern(**p)['metrics']['length'],6)
    def test_exact_via(self):
        self.assertEqual(a.via_select(**r.D['D10-F11'][1])['metrics']['selected'],'b')
    def test_ppa_budget(self):
        self.assertFalse(a.ppa(**r.D['D06-F15'][1])['metrics']['fits'])
    def test_catalog(self):
        self.assertEqual(len(catalog()),400)
        self.assertEqual(sum(row['upgrade_admitted'] for row in catalog()),len(cumulative_admissions()))
