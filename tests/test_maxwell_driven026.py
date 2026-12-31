import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.maxwell_driven_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture(n=6):
    p=copy.deepcopy(DEFAULT);p.update(width_m=.03,depth_m=.02,mesh=[n,n,n],analytic_reference=False);p["layers"][0]["thickness_m"]=.04
    d={"epsilon_r":{"Conductive solid":2.},"mu_r":{"Conductive solid":1.},"conductivity_s_m":{"Conductive solid":.1},"frequency_hz":2e9,"current_source":{"kind":"rectangular_sine_z","amplitude_a_m2":1.}}
    return p,d
class DrivenMaxwell(unittest.TestCase):
    def test_analytic_and_refinement(self):
        p,d=fixture(6);a=solve(p,d);p,d=fixture(9);b=solve(p,d)
        self.assertGreater(b["analytic_references"]["modal_amplitude_grade"],a["analytic_references"]["modal_amplitude_grade"])
        self.assertGreater(b["analytic_references"]["modal_amplitude_grade"],95.)
        self.assertLess(b["analytic_references"]["relative_vector_l2_error"],a["analytic_references"]["relative_vector_l2_error"])
        self.assertAlmostEqual(b["metrics"]["dissipated_power_w"],b["metrics"]["source_input_power_w"],places=12)
    def test_amplitude_and_zero(self):
        p,d=fixture();a=solve(p,d);d["current_source"]["amplitude_a_m2"]=2.;b=solve(p,d)
        self.assertAlmostEqual(b["metrics"]["dissipated_power_w"]/a["metrics"]["dissipated_power_w"],4.,places=8)
        d["current_source"]["amplitude_a_m2"]=0.;self.assertEqual(solve(p,d)["metrics"]["dissipated_power_w"],0.)
    def test_invalid_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"conductivity_s_m":{"Conductive solid":0.}})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"maxwell_driven","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
