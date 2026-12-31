import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.duct_flow_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,10,10];p["analytic_reference"]=False
    return p,{"dynamic_viscosity_pa_s":.001,"density_kg_m3":1000.,"pressure_gradient_pa_m":10.,"analytic_reference":True}
class DuctFlow(unittest.TestCase):
    def test_fourier_reference_refinement(self):
        p,d=fixture();a=solve(p,d);p["mesh"]=[2,16,12];b=solve(p,d)
        self.assertGreater(b["analytic_references"]["grade"],a["analytic_references"]["grade"])
        self.assertGreater(b["analytic_references"]["grade"],98.)
        self.assertAlmostEqual(b["metrics"]["viscous_dissipation_w"],b["metrics"]["pressure_power_w"],places=12)
    def test_linear_and_zero(self):
        p,d=fixture();a=solve(p,d);d["pressure_gradient_pa_m"]*=2;b=solve(p,d);self.assertAlmostEqual(b["metrics"]["volume_flow_m3_s"]/a["metrics"]["volume_flow_m3_s"],2.,places=8)
        d["pressure_gradient_pa_m"]=0.;self.assertEqual(solve(p,d)["metrics"]["volume_flow_m3_s"],0.)
    def test_invalid_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"dynamic_viscosity_pa_s":0.})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"duct_flow","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
