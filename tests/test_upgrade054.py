import unittest,random,copy
from eda.family_grid_extended import STRATEGIES,recipes
from eda.upgrade054.reference import KERNELS,verify
from eda.upgrade054.unified import compare,admitted
from eda.spec import clean
class Upgrade054(unittest.TestCase):
    def test_admitted(self):
        self.assertEqual(len(admitted()),6)
    def test_replay_grid(self):
        rng=random.Random(43)
        for f,s in STRATEGIES.items():
            for i,j in [(0,0),(99,99)]+[(rng.randrange(100),rng.randrange(100)) for _ in range(10)]:
                p,e=recipes()[f].factory(i,j);o=clean(KERNELS[f](**p))
                with self.subTest(f=f,i=i,j=j):self.assertTrue(verify(f,p,o,e))
    def test_routing(self):
        for f,s in STRATEGIES.items():
            r=compare(f,s.defaults)
            with self.subTest(f=f):self.assertEqual(r['selected'],'upgrade');self.assertEqual(r['schema'],'extended-v1')
    def test_affine_count(self):
        f='D16-F07';p=dict(width=4,lhs_a=4,lhs_b=8,rhs_a=0,rhs_b=0,lhs_offset=4,rhs_offset=0);r=KERNELS[f](**p)
        self.assertEqual(r['equal_assignments'],sum((4*i+8*j+4)%16==0 for i in range(16) for j in range(16)))
