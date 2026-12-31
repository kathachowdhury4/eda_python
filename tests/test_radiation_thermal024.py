import unittest,copy
import numpy as np
from scipy.constants import Stefan_Boltzmann
from eda.simulation_project import DEFAULT
from eda.radiation_thermal_project import solve
from eda.spec import ValidationError
class Radiation(unittest.TestCase):
    def fixture(self):
        p=copy.deepcopy(DEFAULT);p.update(mesh=[2,2,12],voltage_v={"z_min":0.,"z_max":0.},temperature_k={},analytic_reference=False)
        p["layers"][0]["heat_w_m3"]=2e6
        d={"radiation":{"z_max":{"emissivity":.8,"ambient_k":300.}},"initial_temperature_k":350.,"relative_tolerance":1e-9,"max_iterations":50}
        return p,d
    def test_independent_slab_reference(self):
        p,d=self.fixture();s=solve(p,d);z=np.asarray(s["field"]["geometry"]["vertices_m"])[:,2];T=np.asarray(s["field"]["field"]["nodal_values"])
        q=2e6;H=.002;k=20.;surface=(300.**4+q*H/(.8*Stefan_Boltzmann))**.25;exact=surface+q*(H*H-z*z)/(2*k)
        self.assertGreaterEqual(100*(1-np.max(np.abs(T-exact))/(surface-300.)),95.)
        self.assertAlmostEqual(s["metrics"]["radiation_out_w"],q*.004*.004*H,places=9)
    def test_zero_and_convection(self):
        p,d=self.fixture();p["layers"][0]["heat_w_m3"]=0.;s=solve(p,d);self.assertAlmostEqual(s["metrics"]["max_temperature_k"],300.,places=6)
        p["layers"][0]["heat_w_m3"]=2e6;p["convection"]={"z_max":{"h_w_m2k":20.,"ambient_k":300.}};s=solve(p,d)
        self.assertGreater(s["metrics"]["convection_out_w"],0);self.assertLess(s["metrics"]["heat_balance_w"],1e-9)
    def test_invalid(self):
        p,d=self.fixture();d["radiation"]["z_max"]["emissivity"]=1.1
        with self.assertRaises(ValidationError):solve(p,d)

    def test_project_export(self):
        import tempfile,hashlib,json
        from pathlib import Path
        from eda.engineering_project import execute
        p,d=self.fixture()
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"rad";s=execute(dict(geometry={"kind":"embedded"},project=p,analysis="radiation",controls=d),out)
            self.assertGreater(s["metrics"]["radiation_out_w"],0)
            for f,h in json.loads((out/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((out/f).read_bytes()).hexdigest(),h)
