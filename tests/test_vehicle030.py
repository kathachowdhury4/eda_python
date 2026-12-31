import unittest,tempfile,json,hashlib,copy
from pathlib import Path
from eda.vehicle_interfaces030 import write_arxml,read_arxml,simulate_scenario,execute
from eda.spec import ValidationError
G=dict(package='Demo',interfaces=['BatteryStatus'],components=[dict(name='Bms',ports=[dict(name='status',direction='provide',interface='BatteryStatus')]),dict(name='Controller',ports=[dict(name='status',direction='require',interface='BatteryStatus')])])
S=dict(initial_gap_m=20.,ego_speed_m_s=10.,lead_speed_m_s=8.,dt_s=.5,ego_accel_m_s2=[0.,0.,-2.,-2.],lead_accel_m_s2=[0.]*4,sensor_valid=[True,False,True,True])
N=dict(bitrate_bps=1000000,frames=[dict(identifier=1,release_s=0.,deadline_s=.01,duration_bits=100)])
class Vehicle(unittest.TestCase):
 def test_component_roundtrip_and_invalid(self):
    with tempfile.TemporaryDirectory() as t:
      f=Path(t)/'x.arxml';write_arxml(G,f);self.assertEqual(read_arxml(f),G)
      bad=copy.deepcopy(G);bad['components'][1]['ports'][0]['interface']='Missing'
      with self.assertRaises(ValidationError):write_arxml(bad,f)
      f.write_text('<!DOCTYPE a [<!ENTITY b "x">]><a>&b;</a>')
      with self.assertRaises(ValidationError):read_arxml(f)
 def test_scenario_analytic_and_export(self):
    r=simulate_scenario(S);self.assertEqual([x['gap_m'] for x in r['history']],[19.,18.,17.25,17.]);self.assertIsNone(r['history'][1]['synthetic_range_m'])
    r=simulate_scenario(dict(S,initial_gap_m=.5));self.assertTrue(r['history'][0]['collision_at_or_before_sample'])
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';execute(dict(components=G,scenario=S,network=N),d)
      for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
