import unittest,random
from eda.upgrade047 import registry as r,scientific as s,algorithms as a
from eda.upgrade047.unified import admissions,catalog,cumulative_admissions
class Upgrade047(unittest.TestCase):
    def test_admissions(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_maxwell_scaled(self):
        for size in (1e-12,.01,1.):
            p=dict(size=size,n=2,wavenumber=1/size,loss=.1)
            self.assertTrue(r.certify('D14-F01',p,s.maxwell(**p)))
    def test_exact_area_budget(self):
        p=r.D['D07-F09'][1];self.assertTrue(r.certify('D07-F09',p,a.area_map(**p)));self.assertEqual(a.area_map(**p)['metrics']['area'],3.)
    def test_fault_random(self):
        rng=random.Random(47)
        for _ in range(75):
            ins=['a','b','c','d'];names=ins.copy();gates=[]
            for i in range(6):
                ident=f'n{i}';gates.append(dict(id=ident,op=rng.choice(['AND','OR','XOR','NAND','NOR']),args=rng.sample(names,2)));names.append(ident)
            p=dict(net=dict(inputs=ins,gates=gates,outputs=names[-2:]),fault_net=rng.choice(names),stuck=rng.randrange(2))
            self.assertTrue(r.certify('D16-F16',p,a.dalgorithm(**p)))
    def test_catalog(self):
        self.assertEqual(len(catalog()),400)
        self.assertEqual(sum(row['upgrade_admitted'] for row in catalog()),len(cumulative_admissions()))
