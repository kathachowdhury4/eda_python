import unittest
from eda.upgrade040 import registry as r,unified as u
from eda.models import MODELS
class Upgrade040(unittest.TestCase):
    def test_candidate_reference(self):
        for fid,(_,_,stress,_) in r.N.items():
            for params in (None,stress):
                with self.subTest(fid=fid,stress=params is not None):
                    a=r.compare(fid,params,include_output=False)
                    self.assertTrue(a['comparison'][1]['eligible'],a)
    def test_catalog(self):
        self.assertEqual(len(u.catalog()),400)
        self.assertEqual(sum(x['upgrade_admitted'] for x in u.catalog()),len(u.cumulative_admissions()))
        for fid in u.admissions():self.assertTrue(u.compare(fid)['family_admitted'])
    def test_invalid(self):
        from eda.upgrade040 import kernels as k
        with self.assertRaises(Exception):k.mm1(2,1)
        with self.assertRaises(Exception):k.diffusion([1.,2.],1.,1.,0.,1.,1)
if __name__=='__main__':unittest.main()
