import unittest,tempfile,subprocess,hashlib,json
from pathlib import Path
from eda.automotive_loop029 import execute,run
from eda.spec import ValidationError
B=dict(capacity_ah=10.,r0_ohm=.02,r1_ohm=.04,c1_f=500.,ocv_empty_v=3.,ocv_full_v=4.2,initial_soc=.8,initial_polarization_v=0.,dt_s=1.)
C=dict(soc_min=.2,voltage_min_v=3.,max_discharge_a=5.)
N=dict(bitrate_bps=1000,sensor_id=10,sensor_bits=100,deadline_s=.2,background_frames=[dict(identifier=0,release_s=1.,deadline_s=.8,duration_bits=300)])
S=dict(battery=B,controller=C,network=N,requests_a=[8.,8.,8.,8.,8.],sensor_valid=[True,True,True,False,True])
class Loop(unittest.TestCase):
 def test_network_feedback_plant_and_sil(self):
    with tempfile.TemporaryDirectory() as tmp:
      p=Path(tmp);lib=p/'limiter.so';src=Path(__file__).resolve().parents[1]/'eda/native/mil_limiter.c'
      subprocess.run(['cc','-Wall','-Wextra','-Werror','-O2','-shared','-fPIC',str(src),'-o',str(lib)],check=True)
      r=execute(S,p/'out',lib);rows=r['history'];self.assertEqual([x['command_next_a'] for x in rows],[5.,0.,5.,0.,5.]);self.assertEqual([x['applied_current_a'] for x in rows],[0.,5.,0.,5.,0.])
      self.assertAlmostEqual(rows[-1]['soc'],.8-10/36000,places=12);self.assertEqual(r['sil']['matched_vectors'],5);self.assertEqual(r['network']['deadline_misses'],1)
      for f,h in json.loads((p/'out'/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((p/'out'/f).read_bytes()).hexdigest(),h)
 def test_threshold_variant_and_failure(self):
    r=run(dict(S,battery=dict(B,initial_soc=.1)));self.assertTrue(all(x['applied_current_a']==0 and x['controller_inhibit'] for x in r['history']))
    with self.assertRaises(ValidationError):run(dict(S,network=dict(N,deadline_s=2.)))
