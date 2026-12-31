import unittest,random
from eda.upgrade043 import registry as r
from eda.models import MODELS
class NextUpgrades(unittest.TestCase):
    def test_candidates(self):
        for fid,v in {**r.N,**r.D}.items():
            for p in (None,v[2] if fid in r.N else v[1]):
                with self.subTest(fid=fid):
                    self.assertTrue(r.compare(fid,p,include_output=False)['comparison'][1]['eligible'])
    def test_coherence(self):
        rng=random.Random(43)
        for _ in range(100):
            p=dict(events=[[rng.randrange(2),rng.choice(['R','W'])] for _ in range(100)])
            self.assertTrue(r.certify('D06-F12',p,r.k.msi(**p)))
