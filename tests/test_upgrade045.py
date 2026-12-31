import unittest,random,json
from eda.upgrade045 import registry as r,digital as d,layout as l,more as m,physics as p
from eda.upgrade045.unified import admissions,cumulative_admissions,catalog
from eda.spec import ValidationError
class Upgrade045(unittest.TestCase):
    def test_admitted_nominals_and_stress(self):
        for fid in admissions():
            for args in (None,r.D[fid][1]):
                with self.subTest(fid=fid):
                    self.assertTrue(r.compare(fid,args,include_output=False)['comparison'][1]['eligible'])
    def test_partition_and_layer_random(self):
        rng=random.Random(45)
        for _ in range(60):
            n=rng.randrange(2,16);p=dict(output=[rng.randrange(3) for _ in range(n)],transitions=[[rng.randrange(n) for _ in range(3)] for i in range(n)])
            self.assertTrue(r.certify('D07-F14',p,d.seq_reduce(**p)))
            a=[rng.sample(range(4),rng.randrange(1,5)) for _ in range(n)];c=[[rng.randint(1,5) for _ in range(4)] for _ in a];p=dict(allowed=a,costs=c,via_cost=rng.randint(0,5))
            self.assertTrue(r.certify('D10-F15',p,l.layers(**p)))
    def test_pareto_random(self):
        rng=random.Random(450)
        for _ in range(100):
            p=dict(points=[[rng.randrange(8) for _ in range(3)] for i in range(50)],max_delay=5.)
            self.assertTrue(r.certify('D12-F20',p,l.power_pareto(**p)))
    def test_layout_cycle_rejects(self):
        with self.assertRaises(ValidationError):l.hierarchy({'A':{'rects':[],'instances':[{'cell':'A','offset':[0,0]}]}},'A')
    def test_small_scale_decoupling(self):
        self.assertAlmostEqual(m.decap(1e-200,1e-200,1e-300)['metrics']['required_cap_f']/1e-100,1.)
    def test_selector_catalog(self):
        rows=catalog();self.assertEqual(len(rows),400)
        self.assertEqual(sum(x['upgrade_admitted'] for x in rows),len(cumulative_admissions()))
