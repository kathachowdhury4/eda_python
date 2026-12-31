import unittest,math,json,tempfile
from pathlib import Path
import numpy as np
from eda.compact_research import MODELS,configuration
from eda.upgrade077.device import evaluate,parasitics
from eda.upgrade077.reference import check,state
from eda.upgrade070.mna import Circuit
from eda.upgrade072.netlist import parse
from eda.upgrade072.analysis import run_analyses
from eda.workflow031 import run,verify
from eda.errors import ValidationError
class CompactChargeUpgrade(unittest.TestCase):
    def test_all_family_corners(self):
        for f in MODELS:
            for s in (1,100,5050,9901,10000):
                p=configuration(f,s)['parameters'];o=evaluate(f,p,1e9);r=check(f,p,o)
                self.assertTrue(r['passed'],(f,s,r))
                self.assertGreaterEqual(r['grade'],95.)
    def test_parasitics(self):
        with self.assertRaises(ValidationError):parasitics({'junction_builtin_v':.2})
        with self.assertRaises(ValidationError):parasitics({'gate_source_overlap_fraction':-1.})
        with self.assertRaises(ValidationError):parasitics({'wrong':1.})
    def test_circuit_small_signal(self):
        f='D03-F10';p=MODELS[f].params(None);g=p['vgs'];v=p['vds'];c=parasitics();ref=state(f,p,c);R=100.;supply=float(v+R*ref[1])
        net=f'.model m RCD077 {f}\nVg g 0 DC {g} AC .01\nVs s 0 DC {supply}\nR1 s d {R}\nM1 d g 0 m\n.op\n.ac lin 3 1meg 10meg\n.end'
        results=run_analyses(parse(net),{'g':g,'d':v-.01,'s':supply});self.assertEqual(results['op_1']['device_states']['m1']['revision'],'RCD-U077')
        h=1e-5;dg=(state(f,dict(p,vgs=g+h),c)-state(f,dict(p,vgs=g-h),c))/(2*h);dv=(state(f,dict(p,vds=v+h),c)-state(f,dict(p,vds=v-h),c))/(2*h)
        for row in results['ac_2']['rows']:
            w=2*math.pi*row['frequency_hz'];expected=-.01*(dg[1]+1j*w*dg[4])/(1/R+dv[1]+1j*w*dv[4]);got=row['node_voltages']['d'];self.assertAlmostEqual(complex(got['real_v'],got['imag_v']),expected,places=8)
    def test_workflow(self):
        with tempfile.TemporaryDirectory() as t:
            out=Path(t)/'r';r=run({'kind':'compact_charge_upgrade','project':{'family_id':'D03-F04','slot':5000}},out);self.assertTrue(verify(out)['verified']);self.assertGreater(r['result']['grade'],95)
if __name__=='__main__':unittest.main()
