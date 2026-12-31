import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.modal_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture(n=8):
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,n];p["analytic_reference"]=False;p["layers"][0].update(young_pa=1e7,poisson=0.);p["traction_pa"]={}
    return p,{"density_kg_m3":{"Conductive solid":1000.},"mode_count":12,"analytic_axial_reference":True}
class Modal(unittest.TestCase):
    def test_reference_and_refinement(self):
        p,d=fixture(5);a=solve(p,d);p,d=fixture(10);b=solve(p,d)
        self.assertGreater(b["analytic_references"]["grade"],a["analytic_references"]["grade"])
        self.assertGreater(b["analytic_references"]["modal_assurance"],.99)
        self.assertLess(b["metrics"]["mass_orthogonality_error"],1e-8)
    def test_density_scaling(self):
        p,d=fixture();a=solve(p,d);d["density_kg_m3"]["Conductive solid"]=4000.;b=solve(p,d)
        self.assertAlmostEqual(a["metrics"]["first_frequency_hz"]/b["metrics"]["first_frequency_hz"],2.,places=8)
    def test_bad_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"density_kg_m3":{"Conductive solid":0.}})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"analysis":"modal","project":p,"controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
