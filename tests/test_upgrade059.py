import random,unittest
from functools import lru_cache
from eda.upgrade059.packing import blossom,lut,regions
from eda.upgrade059.reference import verify
from eda.upgrade057.array import farfield
from eda.family_grid import configuration
from eda.upgrade045.more_reference import certify
class Upgrade059(unittest.TestCase):
    def test_blossom_against_independent_subset_dp(self):
        rng=random.Random(59)
        for n in range(2,13):
            for _ in range(12):
                A=[[] for _ in range(n)]
                for i in range(n):
                    for j in range(i+1,n):
                        if rng.random()<.4:A[i].append(j);A[j].append(i)
                @lru_cache(None)
                def opt(mask):
                    if not mask:return 0
                    i=(mask&-mask).bit_length()-1;rest=mask^(1<<i)
                    return max([opt(rest)]+[1+opt(rest^(1<<j)) for j in A[i] if rest>>j&1])
                pairs=blossom(A);self.assertEqual(len(pairs),opt((1<<n)-1))
    def test_large_lut_and_region(self):
        for f in ('D08-F02','D08-F08'):
            for s in (1,201,5050,10000):
                p=configuration(f,s)['parameters']
                if p is not None:self.assertTrue(verify(f,p,(lut if f=='D08-F02' else regions)(**p)))
    def test_nonclique_lut(self):
        p=dict(functions=[dict(name=f'f{i}',inputs=list(x)) for i,x in enumerate([('a','b'),('b','c'),('c','d'),('d','e'),('e','a'),('a','c')])],max_inputs=3);self.assertTrue(verify('D08-F02',p,lut(**p)))
    def test_rf_null(self):
        p=configuration('D14-F20',20)['parameters'];self.assertTrue(certify('D14-F20',p,farfield(**p)))
        self.assertEqual(farfield([1.,1.],.5,1.,0.)['metrics']['normalized_power'],0.)
