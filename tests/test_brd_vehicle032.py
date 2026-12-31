import unittest,math,tempfile
from pathlib import Path
from eda.brd_vehicle032 import cell_pack,capacity_estimator,periodic,rte,network,scenario,execute,diagnostics
from eda.spec import ValidationError
from eda.workflow031 import verify
C=dict(capacity_ah=2.,soc=.8,temperature_k=300.,r_ref_ohm=.1,r_temp_per_k=.001,thermal_capacity_j_k=10.,heat_transfer_w_k=1.,ocv_empty_v=3.,ocv_full_v=4.)
P=dict(cells=[C,dict(C,soc=.7)],current_a=[1.],dt_s=1.,ambient_k=300.,balance_threshold=.05,balance_current_a=.1)
T=dict(horizon_ticks=12,tasks=[dict(name='a',period=4,deadline=4,cost=1,priority=0,phase=0),dict(name='b',period=6,deadline=6,cost=2,priority=1,phase=0)])
R=dict(release='research-v1',profile='Classic',signals={'a':1.,'b':0.,'c':0.},runnables=[dict(name='f',period=1,input='a',output='b',gain=2.,offset=0.),dict(name='g',period=1,input='b',output='c',gain=3.,offset=0.)],horizon_ticks=3)
N=dict(protocol='CAN-FD abstract',nominal_bps=1e6,data_bps=2e6,retry_limit=1,frames=[dict(release_s=0.,header_bits=20,data_bits=40,errors=1,jitter_s=1e-5),dict(release_s=0.,header_bits=20,data_bits=40,errors=2,jitter_s=0.)])
S=dict(dt_s=.1,steps=100,initial_speed_m_s=0.,target_speed_m_s=10.,mass_kg=1000.,gain_n_per_m_s=100.,drag_n_per_m_s=0.,max_force_n=10000.,dropout=[])
class Vehicle(unittest.TestCase):
 def test_pack_and_capacity(self):
    r=cell_pack(P)['history'][0];self.assertAlmostEqual(r['soc'][0],.8-1.1/7200);self.assertAlmostEqual(r['soc'][1],.7-1/7200);self.assertEqual(r['balance_current_a'],[.1,0.]);self.assertAlmostEqual(r['temperature_k'][1],300+.1*(1-math.exp(-.1)));self.assertLess(r['charge_residual_c'],1e-9)
    r=capacity_estimator(dict(current_a=[1.,2.,3.],soc=[.8,.8-1/7200,.8-3/7200,.8-6/7200],dt_s=1.,rated_ah=2.5));self.assertAlmostEqual(r['capacity_ah'],2.);self.assertAlmostEqual(r['soh'],.8)
    with self.assertRaises(ValidationError):capacity_estimator(dict(current_a=[1.,2.],soc=[.5,.5,.5],dt_s=1.,rated_ah=2.))
 def test_scheduler_and_rte(self):
    r=periodic(T);self.assertEqual(r['misses'],[]);self.assertEqual(r['trace'][:3],[(0,'a',0),(1,'b',0),(2,'b',0)])
    bad=dict(T,tasks=[dict(T['tasks'][0],cost=4),T['tasks'][1]]);self.assertTrue(periodic(bad)['misses'])
    a=rte(R)['history'];self.assertEqual(a[0]['signals']['c'],0.);self.assertEqual(a[1]['signals']['c'],6.);self.assertEqual(rte(dict(R,profile='Adaptive'))['history'],a)
 def test_network_faults_and_scenario(self):
    r=network(N)['frames'];self.assertAlmostEqual(r[0]['finish_s'],9e-5);self.assertTrue(r[0]['delivered']);self.assertFalse(r[1]['delivered'])
    for p in ('LIN abstract','Ethernet abstract'):self.assertAlmostEqual(network(dict(N,protocol=p))['frames'][0]['finish_s'],1.3e-4)
    r=scenario(S)['history'];self.assertAlmostEqual(r[-1]['speed_m_s'],10*(1-.99**100));a=scenario(dict(S,dropout=[10]))['history'];self.assertEqual(a[10]['mode'],'INHIBITED');self.assertLess(a[-1]['speed_m_s'],r[-1]['speed_m_s'])
    d=diagnostics(dict(codes={'SENSOR':2},samples=[dict(active=['SENSOR'],clear=False),dict(active=['SENSOR'],clear=False),dict(active=[],clear=False),dict(active=[],clear=True)]));self.assertEqual(d['history'],[[],['SENSOR'],['SENSOR'],[]])
    with tempfile.TemporaryDirectory() as t:
     for k,s in [('pack',P),('periodic',T),('rte',R),('network',N),('scenario',S)]:
      d=Path(t)/k;execute(dict(analysis=k,controls=s),d);self.assertTrue(verify(d)['verified'])
