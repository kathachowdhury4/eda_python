import unittest,random
from eda.upgrade044 import registry as r
from eda.upgrade044 import digital_more as k,digital_reference as ref
class Upgrade044(unittest.TestCase):
    def test_candidates(self):
        for fid,v in {**r.N,**r.D}.items():
            for p in (None,v[2] if fid in r.N else v[1]):
                with self.subTest(fid=fid):
                    self.assertTrue(r.compare(fid,p,include_output=False)['comparison'][1]['eligible'])
    def test_random_cover(self):
        rng=random.Random(44)
        for w in range(2,6):
            for _ in range(20):
                ones=[i for i in range(1<<w) if rng.random()<.4] or [0]
                p=dict(inputs=list('abcde')[:w],minterms=ones)
                self.assertTrue(ref.certify('D05-F05',p,k.minimize(**p)),p)
    def test_random_buffer(self):
        rng=random.Random(440)
        for _ in range(100):
            p=dict(hops=rng.randrange(1,9),flits=rng.randrange(1,20),buffer=rng.randrange(1,5),cycles=50,sink_ready=[rng.random()<.7 for _ in range(50)])
            self.assertTrue(ref.certify('D06-F03',p,k.wormhole(**p)),p)
