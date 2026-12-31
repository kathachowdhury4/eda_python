import copy,unittest,tempfile
from pathlib import Path
import numpy as np
from eda.simulation_project import DEFAULT
from eda.thermal_contact_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,3,3];p["analytic_reference"]=False
    p["layers"][0].update(thickness_m=.001,k_w_mk=10.)
    p["layers"].append(dict(p["layers"][0],name="Second",thickness_m=.002,k_w_mk=5.))
    p["temperature_k"]={"z_min":300.,"z_max":360.}
    return p,{"interface_conductance_w_m2k":[2000.]}
class ThermalContact(unittest.TestCase):
    def test_series_resistance(self):
        p,d=fixture();out=solve(p,d);m=out["metrics"];q=60*.004*.004/(.001/10+.002/5+1/2000)
        self.assertAlmostEqual(m["interface_heat_w"][0],q,places=10);self.assertAlmostEqual(m["interface_jump_k"][0],30.,places=8)
        self.assertGreaterEqual(out["analytic_references"]["series_resistance_heat_w"]["grade"],95)
    def test_three_layers_and_refinement(self):
        p,d=fixture();p["layers"].append(dict(p["layers"][0],name="Third",thickness_m=.003,k_w_mk=15.));d["interface_conductance_w_m2k"].append(1000.)
        a=solve(p,d);p["mesh"]=[3,4,4];b=solve(p,d)
        np.testing.assert_allclose(a["metrics"]["interface_heat_w"],b["metrics"]["interface_heat_w"],rtol=1e-9)
    def test_zero_invalid_and_export(self):
        p,d=fixture();p["temperature_k"]["z_max"]=300.;self.assertLess(abs(solve(p,d)["metrics"]["hot_reaction_w"]),1e-10)
        with self.assertRaises(ValidationError):solve(p,{"interface_conductance_w_m2k":[0.]})
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"analysis":"thermal_contact","controls":d,"project":p},path)
            self.assertTrue((path/"manifest.json").exists());self.assertTrue((path/"viewer.html").exists())
