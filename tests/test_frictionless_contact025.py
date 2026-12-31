import copy,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.frictionless_contact_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,3];p["analytic_reference"]=False;p["layers"][0].update(young_pa=1e8,poisson=0.);p["traction_pa"]={"z_max":[0.,0.,-1e6]}
    return p,{"contact_face":"z_max","gap_m":1e-5,"direction":[0,0,1],"max_iterations":20,"relative_tolerance":1e-8,"analytic_axial_reference":True}
class FrictionlessContact(unittest.TestCase):
    def test_closed_and_open(self):
        p,d=fixture();s=solve(p,d);self.assertAlmostEqual(s["metrics"]["contact_force_n"],8.,places=8);self.assertEqual(s["metrics"]["active_contact_nodes"],s["metrics"]["contact_nodes"])
        self.assertGreater(s["analytic_references"]["force_grade"],99.)
        d["gap_m"]=3e-5;s=solve(p,d);self.assertEqual(s["metrics"]["active_contact_nodes"],0);self.assertEqual(s["metrics"]["contact_force_n"],0)
    def test_zero_gap_and_refinement(self):
        p,d=fixture();d["gap_m"]=0.;a=solve(p,d);p["mesh"]=[3,3,4];b=solve(p,d);self.assertAlmostEqual(a["metrics"]["contact_force_n"],16.,places=8);self.assertAlmostEqual(b["metrics"]["contact_force_n"],16.,places=8)
    def test_bad_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"gap_m":-1})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"frictionless_contact","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
