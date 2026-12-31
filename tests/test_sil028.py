import unittest,tempfile,subprocess,random,ctypes
from pathlib import Path
from eda.automotive_simulation import sil_compare
class SilTest(unittest.TestCase):
 def test_compiled_independent_limiter(self):
    rng=random.Random(27)
    samples=[dict(soc=s,voltage_v=v,requested_a=i,sensor_valid=f) for s in (.19,.2,.21) for v in (2.99,3.,3.01) for i in (0.,4.,5.,8.) for f in (True,False)]
    samples += [dict(soc=rng.random(),voltage_v=2+rng.random()*3,requested_a=rng.random()*10,sensor_valid=bool(rng.randrange(2))) for i in range(1000)]
    with tempfile.TemporaryDirectory() as tmp:
      dll=Path(tmp)/'limiter.so';src=Path(__file__).resolve().parents[1]/'eda/native/mil_limiter.c'
      subprocess.run(['cc','-Wall','-Wextra','-Werror','-O2','-shared','-fPIC',str(src),'-o',str(dll)],check=True)
      r=sil_compare(dict(soc_min=.2,voltage_min_v=3.,max_discharge_a=5.,samples=samples),dll);self.assertEqual(r['matched_vectors'],1072);self.assertEqual(len(r['binary_sha256']),64)
