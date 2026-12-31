import unittest,copy,math,tempfile
from pathlib import Path
from eda.integration031 import fanout,die_link,mixed_signal,execute
from eda.workflow031 import verify
from eda.spec import ValidationError
from test_package030 import R
L=dict(lengths_m=[.01,.01],velocity_m_s=2e8,attenuation_np_m=10.,source_differential_v=1.,frequency_hz=[0.,1e9,2e9],impedance_ohm=50.)
M=dict(digital=[1]*5+[0]*5,step_s=.001,resistance_ohm=1000.,capacitance_f=1e-6,logic_voltage_v=1.,low_v=.3,high_v=.7,initial_v=0.)
class Integration(unittest.TestCase):
 def test_fanout_reference(self):
    r=copy.deepcopy(R);del r['nets'];r['blocked']=[];r['spacing_sites']=0
    s=dict(die=[1,1,3,6],signals=[dict(name='a',pad=[1,1,0],ball=[6,1,0]),dict(name='b',pad=[1,5,0],ball=[6,5,0])],routing=r)
    o=fanout(s);self.assertEqual([n['cost'] for n in o['routing']['nets']],[5,5]);self.assertEqual(len(o['routing']['extracted_connectivity']),2)
    s['signals'][0]['ball']=[7,1,0];self.assertEqual(fanout(s)['routing']['nets'][0]['cost'],6)
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'fanout';execute(dict(analysis='fanout',controls=s),d);self.assertTrue(verify(d)['verified'])
    s['signals'][0]['ball']=[2,1,0]
    with self.assertRaises(ValidationError):fanout(s)
 def test_matched_link_and_skew(self):
    r=die_link(L);self.assertTrue(all(abs(x-math.exp(-.1))<1e-12 for x in r['differential_magnitude']));self.assertEqual(r['common_mode_magnitude'],[0.]*3)
    p=dict(L,lengths_m=[.01,.02],attenuation_np_m=0.);r=die_link(p)
    for f,x in zip(L['frequency_hz'],r['differential_magnitude']):self.assertAlmostEqual(x,abs(math.cos(math.pi*f*.01/2e8)))
    self.assertAlmostEqual(r['skew_s'],.01/2e8)
    with self.assertRaises(ValidationError):die_link(dict(L,velocity_m_s=0.))
 def test_mixed_signal_and_export(self):
    for dt in (.0005,.001,.002):
     s=dict(M,step_s=dt);o=mixed_signal(s)
     for j in range(1,6):self.assertAlmostEqual(o['analog_v'][j],1-math.exp(-j*dt/.001))
     for j in range(1,6):self.assertAlmostEqual(o['analog_v'][5+j],(1-math.exp(-5*dt/.001))*math.exp(-j*dt/.001))
    r=mixed_signal(M);self.assertEqual(r['logic'][0],0);self.assertEqual(r['logic'][-1],0);self.assertEqual(r['logic'][2],1)
    with self.assertRaises(ValidationError):mixed_signal(dict(M,high_v=.1))
    with tempfile.TemporaryDirectory() as t:
     for a,s in [('mixed_signal',M),('die_link',L)]:
      d=Path(t)/a;execute(dict(analysis=a,controls=s),d);self.assertTrue(verify(d)['verified'])
