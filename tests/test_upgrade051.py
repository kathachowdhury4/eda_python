import unittest,random
from eda.upgrade051 import registry as r,layout as a,physics as b
from eda.upgrade051.unified import admissions,catalog,cumulative_admissions
class Upgrade051(unittest.TestCase):
    def test_admissions(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_steiner_random(self):
        rng=random.Random(51)
        for _ in range(80):
            p=dict(terminals=[list(x) for x in rng.sample([(x,y) for x in range(-8,8) for y in range(-8,8)],rng.randrange(2,8))])
            self.assertTrue(r.certify('D10-F05',p,a.steiner_dp(**p)))
    def test_meander_capacity(self):
        for L in range(1,20):
            for h in range(1,4):
                p=dict(length=L,target=L+2*((L+1)//2)*h,available_height=h)
                self.assertTrue(r.certify('D10-F13',p,a.lengthmatch(**p)))
    def test_density_random(self):
        rng=random.Random(510)
        for n in range(2,12):
            p=dict(density=[[rng.random()*10 for _ in range(n)] for i in range(n+1)])
            self.assertTrue(r.certify('D09-F08',p,b.density_field(**p)))
    def test_orthotropic_angles(self):
        p=dict(size=.01,young=[1e11,2e11,3e11],shear=[3e10,4e10,5e10],poisson=[.1,.12,.13],alpha=[1e-5,2e-5,3e-5],delta_t=20.,strain=[.001,.002,-.003],angle=0.)
        for angle in (0.,30.,45.,90.,179.,270.):
            p['angle']=angle;self.assertTrue(r.certify('D15-F15',p,b.orthotropic(**p)))
    def test_catalog(self):
        self.assertEqual(len(catalog()),400);self.assertEqual(sum(x['upgrade_admitted'] for x in catalog()),len(cumulative_admissions()))
