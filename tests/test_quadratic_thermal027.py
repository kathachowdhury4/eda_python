import copy,unittest,tempfile,json,hashlib
from pathlib import Path
import numpy as np
from eda.simulation_project import DEFAULT
from eda.quadratic_thermal_project import solve,elevate
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p['mesh']=[2,2,2];p['analytic_reference']=False;p['temperature_k']={'x_min':300.,'x_max':300.};p['layers'][0]['heat_w_m3']=1e7
    return p,dict(analytic_reference=True)
class QuadraticThermal(unittest.TestCase):
    def test_shared_midpoint(self):
        v=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]],float);t=np.array([[0,1,2,3],[0,2,1,4]],int);V,T,edges=elevate(v,t)
        self.assertEqual(len(set(T[0])&set(T[1])),6);self.assertTrue(np.allclose(V[edges[(0,1)]],[.5,0.,0.]))
    def test_exact_quadratic_and_refinement(self):
        p,d=fixture();a=solve(p,d);p['mesh']=[4,3,3];b=solve(p,d)
        for r in (a,b):
            self.assertGreater(r['analytic_references']['grade'],99.999)
            self.assertLess(r['analytic_references']['max_abs_error_k'],1e-8)
            self.assertLess(r['metrics']['energy_balance_error_w'],1e-8)
        self.assertGreater(b['metrics']['nodes'],a['metrics']['nodes'])
    def test_affine_zero_and_bad(self):
        p,d=fixture();p['layers'][0]['heat_w_m3']=0.;p['temperature_k']['x_max']=313.;a=solve(p,d);self.assertGreater(a['analytic_references']['grade'],99.999)
        p['temperature_k']['x_max']=300.;a=solve(p,d);self.assertIsNone(a['analytic_references']['grade'])
        with self.assertRaises(ValidationError):solve(p,{'analytic_reference':1})
    def test_export(self):
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/'out';execute(dict(geometry={'kind':'embedded'},project=p,analysis='quadratic_thermal',controls=d),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
