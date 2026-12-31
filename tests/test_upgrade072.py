import math,tempfile,json,unittest
from pathlib import Path
from eda.upgrade072.netlist import parse,numeric
from eda.upgrade072.analysis import run_analyses,KB
from eda.workflow031 import run,verify
from eda.errors import ValidationError,NumericalError

class HierarchicalSpice(unittest.TestCase):
    def test_numeric(self):
        self.assertAlmostEqual(numeric('{2*r + 5m}',{'r':2.}),4.005)
        for text in ['__import__("os")','2**100','1foo','1/0','[1,2]']:
            with self.assertRaises(ValidationError):numeric(text,{})
    def test_hierarchy_and_noise(self):
        net=""".title test
.param rr=1k
.subckt filt a b params: r=2k c=1n
R1 a b {r}
C1 b 0 {c}
.ends filt
.subckt nested a b params: q=3k
X1 a b filt r={q}
.ends nested
V1 in 0 DC 1 AC 1
X1 in out nested q={rr}
.op
.ac lin 3 1k 1meg
.noise out V1 lin 3 1k 1meg
.dc V1 0 2 .5
.end"""
        p=parse(net);r=run_analyses(p);self.assertIn('nested',p['hierarchy'])
        self.assertAlmostEqual(r['op_1']['node_voltages_v']['out'],1.)
        for ac,n in zip(r['ac_2']['rows'],r['noise_3']['rows']):
            f=ac['frequency_hz'];h=1/(1+2j*math.pi*f*1e-6);v=ac['node_voltages']['out']
            self.assertAlmostEqual(complex(v['real_v'],v['imag_v']),h,places=10)
            self.assertAlmostEqual(n['output_noise_psd_v2_hz']/(4*KB*300*1000),abs(h)**2,places=10)
            self.assertAlmostEqual(n['input_referred_noise_psd']/(4*KB*300*1000),1.,places=10)
        self.assertEqual(len(r['dc_4']['rows']),5)
        self.assertAlmostEqual(r['dc_4']['rows'][-1]['node_voltages_v']['out'],2.)
    def test_controlled(self):
        for k,clause,expected in [('E','E1 out 0 in 0 2',2.),('G','G1 out 0 in 0 2m',-2.),('F','F1 out 0 V1 2',.002),('H','H1 out 0 V1 2k',-2.)]:
            # V1 currents negative into reference under a 1k load.
            n=f'V1 in 0 1 AC 1\nRin in 0 1k\n{clause}\nR1 out 0 1k\n.op\n.ac lin 1 1k 1k\n.end'
            result=run_analyses(parse(n));x=result['op_1']['node_voltages_v']['out']
            self.assertAlmostEqual(x,2. if k=='F' else expected,places=9)
            self.assertAlmostEqual(result['ac_2']['rows'][0]['node_voltages']['out']['real_v'],x,places=9)
    def test_invalid(self):
        for t in ['.include x\n.op','.subckt x a b\nX1 a b x\n.ends\nX1 a b x\n.op','V1 s 0 1\nR1 s z 1k\nC1 q 0 1n\n.op','V1 s 0 1\nR1 s 0 1k\n.op\n.end\nR2 s 0 1k']:
            with self.assertRaises(ValidationError):parse(t)
    def test_compact_and_workflow(self):
        net='''.model n RCD D03-F10
Vg g 0 DC 1.2 AC 0.01
Vd s 0 .61
R1 s d 10
M1 d g 0 n
.op
.ac lin 2 1k 1meg
.end'''
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/'run';r=run({'kind':'hierarchical_spice_research','project':{'netlist':net,'initial_node_voltages':{'g':1.2,'s':.61,'d':.6}}},d)
            self.assertTrue(verify(d)['verified']);self.assertEqual(r['result']['compact_devices'],1);self.assertEqual(len(r['result']['analyses']),2)
if __name__=='__main__':unittest.main()
