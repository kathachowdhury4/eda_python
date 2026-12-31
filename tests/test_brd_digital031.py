import unittest
from eda.brd_digital031 import verilog,atpg,sat_equiv,bmc
from eda.digital import eval_net
from eda.spec import ValidationError
V='module demo(a,b,y); input a,b; output y; and g(y,a,b); endmodule'
class BRDDigital(unittest.TestCase):
 def test_hdl_atpg_and_sat(self):
    n=verilog(V);r=atpg(n);self.assertEqual(r['coverage'],1.);self.assertEqual(len(r['detected']),6)
    for f in r['detected']:self.assertNotEqual(eval_net(n,f['vector']),eval_net(n,f['vector'],(f['site'],f['stuck'])))
    self.assertTrue(sat_equiv(n,verilog(V))['equivalent']);m=verilog(V.replace('and g','or g'));w=sat_equiv(n,m);self.assertFalse(w['equivalent']);self.assertNotEqual(eval_net(n,w['counterexample']),eval_net(m,w['counterexample']))
    with self.assertRaises(ValidationError):verilog(V.replace('and g','assign g'))
 def test_bounded_reachability(self):
    s=dict(initial='a',transitions={'a':['a','b'],'b':['c'],'c':[]},bad=['c'],bound=1)
    self.assertTrue(bmc(s)['safe_within_bound']);r=bmc(dict(s,bound=2));self.assertFalse(r['safe_within_bound']);self.assertEqual(r['trace'],['a','b','c']);self.assertEqual(r['depth'],2)
    with self.assertRaises(ValidationError):bmc(dict(s,bound=-1))
