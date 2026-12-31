import copy,math,json,hashlib,tempfile,unittest
from pathlib import Path
from eda.automotive_simulation import battery_run,can_schedule,mil_controller,execute
from eda.spec import ValidationError
B=dict(capacity_ah=10.,r0_ohm=.02,r1_ohm=.04,c1_f=500.,ocv_empty_v=3.,ocv_full_v=4.2,initial_soc=.8,initial_polarization_v=0.,dt_s=1.,current_a=[2.]*40)
N=dict(bitrate_bps=1000000,frames=[dict(identifier=i,release_s=t,deadline_s=d,duration_bits=1000) for i,t,d in [(10,0.,.004),(1,0.,.004),(0,.0005,.0006),(5,.004,.001)]])
C=dict(soc_min=.2,voltage_min_v=3.,max_discharge_a=5.,samples=[dict(soc=.8,voltage_v=3.8,requested_a=8.,sensor_valid=True),dict(soc=.2,voltage_v=3.8,requested_a=4.,sensor_valid=True),dict(soc=.8,voltage_v=3.8,requested_a=4.,sensor_valid=False)])
class Auto(unittest.TestCase):
 def test_battery_analytic_and_refine(self):
    for dt,n in [(1.,40),(.5,80)]:
      r=battery_run(dict(B,dt_s=dt,current_a=[2.]*n));last=r['history'][-1]
      self.assertAlmostEqual(last['soc'],.8-80/36000,places=12)
      self.assertAlmostEqual(last['polarization_v'],.08*(1-math.exp(-2)),places=12)
      self.assertAlmostEqual(last['terminal_v'],3+1.2*(.8-80/36000)-.04-.08*(1-math.exp(-2)),places=12)
      self.assertLess(r['charge_balance_error_c'],1e-7)
 def test_battery_charge_rest_invalid(self):
    r=battery_run(dict(B,current_a=[-2.,0.]));self.assertGreater(r['final_soc'],.8);self.assertEqual(r['history'][-1]['ohmic_heat_w'],0)
    for spec in [dict(B,capacity_ah=0),dict(B,initial_soc=0.),dict(B,current_a=[float('nan')])]:
      with self.assertRaises(ValidationError):battery_run(spec)
 def test_can_arbitration_deadline(self):
    r=can_schedule(N);self.assertEqual([x['identifier'] for x in r['schedule']],[1,0,10,5])
    self.assertEqual([round(x['finish_s'],6) for x in r['schedule']],[.001,.002,.003,.005]);self.assertEqual(r['deadline_misses'],1)
    self.assertEqual(can_schedule(dict(N,bitrate_bps=4000000))['deadline_misses'],0)
    with self.assertRaises(ValidationError):can_schedule(dict(N,bitrate_bps=0))
 def test_mil_truth_table_and_export(self):
    samples=[dict(soc=s,voltage_v=v,requested_a=7.,sensor_valid=f) for s in (.1,.8) for v in (2.8,3.8) for f in (False,True)]
    r=mil_controller(dict(C,samples=samples));self.assertEqual([x['command_a'] for x in r['outputs']],[0]*7+[5.])
    with self.assertRaises(ValidationError):mil_controller(dict(C,soc_min=1.))
    with tempfile.TemporaryDirectory() as tmp:
      dst=Path(tmp)/'project';result=execute(dict(battery=B,network=N,controller=C),dst)
      self.assertEqual(json.loads((dst/'results.json').read_text()),result)
      for f,h in json.loads((dst/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dst/f).read_bytes()).hexdigest(),h)
