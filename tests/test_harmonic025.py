import copy,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.harmonic_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,12];p["analytic_reference"]=False;p["layers"][0].update(young_pa=1e7,poisson=0.,alpha_per_k=0.);p["traction_pa"]={"z_max":[0.,0.,1000.]}
    d={"density_kg_m3":{"Conductive solid":1000.},"frequency_hz":[0.,1000.,5000.,9000.],"mass_damping_per_s":2500.,"stiffness_damping_s":1e-6,"analytic_axial_reference":True}
    return p,d
class Harmonic(unittest.TestCase):
    def test_analytic_frequency_sweep(self):
        p,d=fixture();s=solve(p,d)
        self.assertAlmostEqual(s["history"][0]["peak_displacement_m"],2e-7,places=12)
        self.assertGreater(min(r["reference_grade"] for r in s["history"]),95.)
        self.assertTrue(all(abs(r["input_power_w"]-r["dissipation_w"])<1e-9 for r in s["history"]))
        self.assertGreater(s["history"][-1]["peak_displacement_m"],s["history"][0]["peak_displacement_m"])
    def test_refinement_and_zero(self):
        p,d=fixture();d["frequency_hz"]=[9000.];a=solve(p,d);p["mesh"]=[2,2,8];b=solve(p,d)
        self.assertGreater(a["history"][0]["reference_grade"],b["history"][0]["reference_grade"])
        p["traction_pa"]["z_max"]=[0.,0.,0.];s=solve(p,d);self.assertEqual(s["metrics"]["peak_displacement_m"],0.)
    def test_invalid_and_project(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"mass_damping_per_s":-1})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"result";execute({"geometry":{"kind":"embedded"},"project":p,"controls":d,"analysis":"harmonic"},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
