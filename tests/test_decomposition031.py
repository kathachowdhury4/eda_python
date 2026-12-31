import unittest,numpy as np,json,tempfile
from pathlib import Path
from eda.workflow031 import verify
from eda.decomposition031 import execute
from eda.decomposition031 import solve,benchmark
from eda.scale_solver import PoissonBox,solve_poisson
from eda.spec import ValidationError
class Decomposition(unittest.TestCase):
 def test_halo_and_reference(self):
    box=PoissonBox((12,10,8),(1.,2.,.7));f=np.random.default_rng(7).normal(size=box.shape);ref,_=solve_poisson(box,f)
    for w in (1,2,3,4):
      a,r=solve(box,f,w);self.assertLess(np.linalg.norm(a-ref)/np.linalg.norm(ref),1e-7);self.assertLess(r['relative_residual'],1e-8)
    with self.assertRaises(ValidationError):solve(box,f,5)
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';execute(dict(shape=list(box.shape),workers=2,lengths_m=list(box.lengths_m),source=f.tolist()),d);self.assertTrue(verify(d)['verified']);self.assertLess(np.linalg.norm(np.load(d/'potential.npy',allow_pickle=False)-ref)/np.linalg.norm(ref),1e-7)
 def test_scale_refinement(self):
    rows=[benchmark(n,w) for n,w in [(16,2),(32,2),(64,4)]]
    for r in rows:self.assertGreater(r['grade'],95);self.assertGreater(r['peak_process_rss_kib'],0);self.assertGreater(r['seconds'],0)
    self.assertLess(rows[-1]['relative_l2_error'],rows[0]['relative_l2_error']);print('DECOMPOSITION_SCALE',json.dumps(rows),flush=True)
