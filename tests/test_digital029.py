import unittest,copy,tempfile,json,hashlib,itertools
from pathlib import Path
from eda.digital_project029 import elaborate,equivalence,timing,timed_simulation,scan_replay,execute
from eda.digital import eval_net
from eda.spec import ValidationError
H=dict(top='top',modules=dict(core=dict(inputs=['a','b'],outputs=['y'],gates=[dict(id='y',op='AND',args=['a','b'])],instances=[]),top=dict(inputs=['a','b','c'],outputs=['y'],gates=[dict(id='y',op='OR',args=['u','w','c'])],instances=[dict(name='i1',module='core',connections=dict(a='a',b='b',y='u')),dict(name='i2',module='core',connections=dict(a='a',b='b',y='w'))])))
T=dict(slow=dict(delays_ns={'AND':[1.,2.],'OR':[2.,4.]},period_ns=10.,setup_ns=.5,hold_ns=.2,uncertainty_ns=.1),fast=dict(delays_ns={'AND':[.4,.7],'OR':[.5,1.]},period_ns=10.,setup_ns=.5,hold_ns=.2,uncertainty_ns=.1))
V=[dict(tick=0,inputs=dict(a='0',b='1',c='0')),dict(tick=10,inputs=dict(a='1',b='1',c='0')),dict(tick=20,inputs=dict(a='X',b='1',c='0')),dict(tick=30,inputs=dict(a='X',b='1',c='1'))]
S=dict(flops=['a','b','c','d','e'],chains=2,vectors=[[1,0],[0,1],[1,1],[0,0]])
class Digital(unittest.TestCase):
 def test_hierarchy_truth_synthesis_counterexample(self):
    n=elaborate(H);self.assertEqual(len(n['gates']),3)
    for a,b,c in itertools.product((0,1),repeat=3):self.assertEqual(eval_net(n,dict(a=a,b=b,c=c))['y'],int((a and b) or c))
    bad=copy.deepcopy(n);next(g for g in bad['gates'] if g['id']=='y')['op']='AND';r=equivalence(n,bad);self.assertFalse(r['equivalent']);v=r['counterexample']['inputs'];self.assertNotEqual(eval_net(n,v),eval_net(bad,v))
    for kind in ('missing','cycle','duplicate'):
      h=copy.deepcopy(H)
      if kind=='missing':del h['modules']['top']['instances'][0]['connections']['b']
      elif kind=='cycle':h['modules']['top']['instances'][0]['module']='top';h['modules']['top']['instances'][0]['connections']['c']='c'
      else:h['modules']['top']['instances'][1]['connections']['y']='u'
      with self.assertRaises(ValidationError):elaborate(h)
 def test_sta_and_timing_event_oracle(self):
    n=elaborate(H);r=timing(n,T);self.assertAlmostEqual(r['slow']['y']['late_ns'],6.);self.assertAlmostEqual(r['slow']['y']['early_ns'],2.);self.assertAlmostEqual(r['slow']['y']['setup_slack_ns'],3.4);self.assertAlmostEqual(r['fast']['y']['late_ns'],1.7)
    r=timed_simulation(n,V,dict(AND=2,OR=3));events=[(x['tick'],x['changes']['y']) for x in r['trace'] if 'y' in x['changes']];self.assertEqual(events,[(5,'0'),(15,'1'),(25,'X'),(33,'1')])
    # Short pulse through inverter is cancelled by inertial delay.
    n=dict(inputs=['a'],outputs=['y'],gates=[dict(id='y',op='NOT',args=['a'])])
    r=timed_simulation(n,[dict(tick=t,inputs={'a':v}) for t,v in [(0,'0'),(10,'1'),(11,'0')]],dict(NOT=3));self.assertEqual([(x['tick'],x['changes']['y']) for x in r['trace'] if 'y' in x['changes']],[(3,'1')])
    with self.assertRaises(ValidationError):timed_simulation(n,V,dict(NOT=0))
 def test_scan_and_project_export(self):
    r=scan_replay(**S);self.assertEqual(r['chains'],[['a','b','c'],['d','e']]);self.assertEqual([x['scan_out'] for x in r['trace']],[[0,0],[0,0],[0,0],[1,1]])
    with tempfile.TemporaryDirectory() as tmp:
     d=Path(tmp)/'project';r=execute(dict(hierarchy=H,timing_corners=T,simulation=dict(transitions=V,delays_ticks=dict(AND=2,OR=3)),scan=S),d)
     self.assertTrue(r['formal']['equivalent']);self.assertEqual(r['formal']['checked_vectors'],8);self.assertEqual(len(r['optimized_netlist']['gates']),2)
     for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
