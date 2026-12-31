import unittest,random,itertools
from eda.upgrade049 import registry as r,digital as a,design as b
from eda.upgrade049.unified import admissions,catalog,cumulative_admissions
class Upgrade049(unittest.TestCase):
    def test_admitted(self):
        for f in admissions():
            for p in (None,r.D[f][1]):
                with self.subTest(f=f):self.assertTrue(r.compare(f,p,include_output=False)['comparison'][1]['eligible'])
    def test_logic4_all_small(self):
        for op in ('AND','NAND','OR','NOR','XOR','NOT','BUF'):
            for v in itertools.product('01XZ',repeat=1 if op in ('NOT','BUF') else 3):
                p=dict(op=op,values=list(v));self.assertTrue(r.certify('D05-F10',p,a.logic4(**p)))
    def test_hungarian_small(self):
        rng=random.Random(49)
        for _ in range(80):
            n=rng.randrange(1,5);S=rng.sample(list(itertools.product(range(8),repeat=2)),n+2);A=rng.choices(S,k=n);p=dict(anchors=[list(x) for x in A],sites=[list(x) for x in S],weights=[rng.randint(1,10) for _ in A])
            o=b.fpga_place(**p);self.assertTrue(r.certify('D08-F12',p,o));cost=min(sum(w*(abs(x-u)+abs(y-v)) for (x,y),(u,v),w in zip(A,P,p['weights'])) for P in itertools.permutations(S,n));self.assertEqual(o['metrics']['cost'],cost)
    def test_cache_random(self):
        rng=random.Random(490)
        for _ in range(120):
            p=dict(addresses=[rng.randrange(40) for _ in range(100)],line_bytes=1,sets=rng.randrange(1,5),ways=rng.randrange(1,5));self.assertTrue(r.certify('D06-F11',p,a.cache(**p)))
    def test_event_random(self):
        rng=random.Random(491)
        for _ in range(80):
            ins=['a','b','c'];names=ins.copy();gates=[]
            for i in range(7):
                name=f'n{i}';gates.append(dict(id=name,op=rng.choice(['XOR','NAND','AND','OR']),args=rng.sample(names,2)));names.append(name)
            p=dict(net=dict(inputs=ins,gates=gates,outputs=names[-2:]),delays={g['id']:rng.randrange(1,5) for g in gates},events=[dict(time=t,signal=s,value=rng.choice('01XZ')) for t in range(8) for s in ins])
            self.assertTrue(r.certify('D16-F01',p,b.eventsim(**p)))
    def test_scan_carry(self):
        rng=random.Random(492)
        for w in range(1,65):
            p=dict(width=w,a=rng.randrange(1<<w),b=rng.randrange(1<<w),carry_in=rng.randrange(2),chain_length=rng.randrange(1,20));self.assertTrue(r.certify('D08-F04',p,b.carry_chain(**p)))
    def test_catalog(self):
        self.assertEqual(len(catalog()),400);self.assertEqual(sum(x['upgrade_admitted'] for x in catalog()),len(cumulative_admissions()))
