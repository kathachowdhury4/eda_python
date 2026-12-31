import unittest
from eda.upgrade041 import registry as r,unified as u,kernels as k
from eda.models import MODELS
class Upgrade041(unittest.TestCase):
    def test_nominal(self):
        for fid in r.D:
            with self.subTest(fid=fid):
                p=MODELS[fid].parameters(None);self.assertTrue(r.certify(fid,p,kernel(r.D[fid][0],p)))
    def test_catalog(self):
        self.assertEqual(len(u.catalog()),400)
        self.assertEqual(sum(x['upgrade_admitted'] for x in u.catalog()),len(u.cumulative_admissions()))
    def test_geometry(self):
        for fid in ('D18-F03','D18-F22'):
            p=MODELS[fid].parameters(None);o=r.D[fid][0](**p);self.assertTrue(r.certify(fid,p,o))
            o['geometry']['surface_triangles'][0]=[0,0,0];self.assertFalse(r.certify(fid,p,o))
    def test_unanchored(self):
        with self.assertRaises(Exception):k.quadratic({'x':[0.,0.]},['a','b'],[['a','b',1.]])
    def test_unreachable(self):
        with self.assertRaises(Exception):k.route(2,2,[0,0],[1,1],[[0,1],[1,0]])
def kernel(f,p):return f(**p)
if __name__=='__main__':unittest.main()
