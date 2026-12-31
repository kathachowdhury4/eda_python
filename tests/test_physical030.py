import unittest,math,tempfile,hashlib,json,copy
from pathlib import Path
from eda.physical_signoff030 import place,clock_project,lvs,erc,pdn,execute
from eda.spec import ValidationError
from test_package030 import R
P=dict(anchors={'L':[0.,0.],'R':[8.,2.]},widths={'A':2,'B':2},edges=[['L','A',1.],['R','A',1.],['L','B',3.],['R','B',1.]],rows=4,sites=10)
C=dict(span_m=.008,levels=2,delay_s_per_m=1e-8,buffer_delay_s=2e-11,period_s=1e-8)
L=dict(schematic=[dict(name='a',terminals=['U1.x','U2.y']),dict(name='b',terminals=['U2.z','U3.x'])],extracted=[dict(name='X',terminals=['U2.y','U1.x']),dict(name='Y',terminals=['U3.x','U2.z'])])
E=dict(ports={'a':dict(direction='output',domain='A'),'b':dict(direction='input',domain='A')},nets=[['a','b']])
D=dict(nodes=['src','a','b'],edges=[dict(a='src',b='a',resistance_ohm=.1,area_m2=1e-8,j_limit_a_m2=1e8),dict(a='a',b='b',resistance_ohm=.2,area_m2=1e-8,j_limit_a_m2=1e8)],voltage_v={'src':1.},loads_a={'a':.2,'b':.3},minimum_v=.85)
class Physical(unittest.TestCase):
 def test_placement_clock_reference(self):
    r=place(P);self.assertEqual(r['targets']['A'],[4.,1.]);self.assertEqual(r['targets']['B'],[2.,.5]);self.assertEqual(r['occupied_sites'],4)
    for l in (1,2,3):
      r=clock_project(dict(C,levels=l));expected=.008*(1-2**(-l))*C['delay_s_per_m']+l*C['buffer_delay_s'];self.assertEqual(r['sinks'],4**l);self.assertAlmostEqual(r['max_latency_s']/expected,1.,places=12);self.assertEqual(r['skew_s'],0.)
    with self.assertRaises(ValidationError):place(dict(P,rows=1,sites=2))
    with self.assertRaises(ValidationError):clock_project(dict(C,levels=0))
 def test_lvs_erc_faults(self):
    self.assertTrue(lvs(L)['equivalent']);short=[dict(name='s',terminals=['U1.x','U2.y','U2.z','U3.x'])];self.assertEqual(len(lvs(dict(L,extracted=short))['merged_nets']),1)
    split=[dict(name=str(i),terminals=[x]) for i,x in enumerate(['U1.x','U2.y','U2.z','U3.x'])];self.assertEqual(len(lvs(dict(L,extracted=split))['split_nets']),2)
    self.assertTrue(erc(E)['passes']);bad=copy.deepcopy(E);bad['ports']['b']['domain']='B';self.assertEqual(erc(bad)['violations'][0]['kind'],'domain_mismatch')
    bad=copy.deepcopy(E);bad['ports']['a']['direction']='input';self.assertEqual(erc(bad)['violations'][0]['kind'],'undriven')
    with self.assertRaises(ValidationError):lvs(dict(L,extracted=short+short))
 def test_pdn_reference_power_and_limits(self):
    for scale in (1.,1.5):
      d=copy.deepcopy(D);d['loads_a']={k:v*scale for k,v in D['loads_a'].items()};r=pdn(d)
      self.assertAlmostEqual(r['node_voltages_v']['a'],1-.05*scale);self.assertAlmostEqual(r['node_voltages_v']['b'],1-.11*scale)
      self.assertAlmostEqual(r['resistive_loss_w'],(.5**2*.1+.3**2*.2)*scale**2);self.assertAlmostEqual(r['source_power_w'],r['load_power_w']+r['resistive_loss_w'])
    d=copy.deepcopy(D);d['edges'][0]['j_limit_a_m2']=1e6;self.assertFalse(pdn(d)['current_density_pass'])
    with self.assertRaises(ValidationError):pdn(dict(D,nodes=D['nodes']+['floating']))
 def test_project_export(self):
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';r=execute(dict(placement=P,clock=C,routing=R,lvs=L,erc=E,pdn=D),d);self.assertTrue(r['lvs']['equivalent']);self.assertTrue(r['erc']['passes'])
      for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
