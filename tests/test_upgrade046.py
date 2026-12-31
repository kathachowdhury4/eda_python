import unittest,random,math
from eda.upgrade046 import registry as r,digital as a,numeric as b,physical as c
from eda.upgrade046.unified import admissions,catalog,cumulative_admissions
from eda.spec import ValidationError
class Upgrade046(unittest.TestCase):
    def test_admissions(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_fsm_random(self):
        rng=random.Random(46)
        for _ in range(150):
            n=rng.randrange(2,12);T={str(i):{'a':str(rng.randrange(n)),'b':str(rng.randrange(n))} for i in range(n)}
            p=dict(initial='0',events=[rng.choice('aab') for _ in range(200)],transitions=T)
            self.assertTrue(r.certify('D05-F12',p,a.fsm(**p)))
    def test_fanout_minimal(self):
        for k in range(2,15):
            for n in range(1,170):
                p=dict(sinks=n,max_fanout=k)
                self.assertTrue(r.certify('D07-F11',p,a.fanout(**p)),(n,k))
    def test_xmg_cycles(self):
        with self.assertRaises(ValidationError):a.xmg({'a':1},[{'id':'b','op':'XOR','args':['a','c']},{'id':'c','op':'XOR','args':['a','b']}],'c')
    def test_routing_exact(self):
        p=r.D['D08-F13'][1];o=b.graph_route(**p);self.assertEqual(o['path'],['s','d','t'])
    def test_ambiguous_enable(self):
        o=a.enable(0,[0,1,1],[0,1,1]);self.assertEqual(o['feasible_enable'],[[0,1],[1],[0,1]])
    def test_steiner_random(self):
        rng=random.Random(460)
        for _ in range(150):
            p=dict(terminals=[[rng.randrange(50),rng.randrange(50)] for _ in range(3)])
            self.assertTrue(r.certify('D10-F04',p,c.steiner(**p)))
    def test_catalog(self):
        self.assertEqual(len(catalog()),400)
        self.assertEqual(sum(row['upgrade_admitted'] for row in catalog()),len(cumulative_admissions()))
