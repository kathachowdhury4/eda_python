import copy,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.maxwell_cavity_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture(n=5,er=1.):
    p=copy.deepcopy(DEFAULT);p.update(width_m=.03,depth_m=.02,mesh=[n,n,n],analytic_reference=False);p["layers"][0]["thickness_m"]=.04
    d={"epsilon_r":{"Conductive solid":er},"mu_r":{"Conductive solid":1.},"mode_count":3,"analytic_rectangular_reference":True}
    return p,d
class MaxwellCavity(unittest.TestCase):
    def test_reference_and_nullspace(self):
        p,d=fixture();s=solve(p,d)
        self.assertGreaterEqual(s["analytic_references"]["first_frequency_hz"]["grade"],95.)
        self.assertEqual(s["metrics"]["gradient_null_modes"],4**3)
        self.assertLess(s["metrics"]["max_relative_eigen_residual"],1e-6)
    def test_dielectric_scaling(self):
        p,d=fixture(5,1.);a=solve(p,d);d["epsilon_r"]["Conductive solid"]=4.;b=solve(p,d)
        self.assertAlmostEqual(a["metrics"]["first_frequency_hz"]/b["metrics"]["first_frequency_hz"],2.,places=8)
    def test_reject_and_export(self):
        p,d=fixture();d["epsilon_r"]["Conductive solid"]=-1.
        with self.assertRaises(ValidationError):solve(p,d)
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"run";s=execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"maxwell_cavity","controls":d},path)
            for f,h in json.loads((path/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((path/f).read_bytes()).hexdigest(),h)
