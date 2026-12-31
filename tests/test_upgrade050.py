import unittest,random,math
from eda.upgrade050 import registry as r,physical as s
from eda.upgrade050.unified import admissions,catalog,cumulative_admissions
class Upgrade050(unittest.TestCase):
    def test_admissions(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_murphy_log_yield(self):
        for z in (0.,1e-300,1e-40,1e-8,1e-4,.1,1.,100.,1e6,1e150):
            p=dict(area=z,density=1.)
            self.assertTrue(r.certify('D17-F14',p,s.murphy(**p)))
    def test_loss_and_reflection(self):
        for L in (0.,1e-100,50.,1e100):
            p=dict(z0=50.,load=L,length=.01,velocity=2e8);self.assertTrue(r.certify('D13-F13',p,s.tdr(**p)))
    def test_monte_narrow(self):
        for a,b in ((-1.,1.),(8.,8.1),(-8.1,-8.),(-100.,100.)):
            p=dict(mean=0.,sigma=1.,lower=a,upper=b,samples=200,seed=24);self.assertTrue(r.certify('D17-F17',p,s.monte(**p)))
    def test_retention_minimal(self):
        p=dict(states=['ON','OFF','ON','RETENTION','OFF','ON','OFF'],preserve=True);o=s.power_states(**p);self.assertEqual(o['metrics']['minimum_retention_insertions'],2);self.assertTrue(r.certify('D12-F10',p,o))
    def test_catalog(self):
        self.assertEqual(len(catalog()),400);self.assertEqual(sum(x['upgrade_admitted'] for x in catalog()),len(cumulative_admissions()))
