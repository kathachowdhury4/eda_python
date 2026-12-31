import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.waveguide_project import solve
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture(n=10):
    p=copy.deepcopy(DEFAULT);p.update(width_m=.03,depth_m=.015,mesh=[n,6,2],analytic_reference=False);p["layers"][0]["thickness_m"]=.02
    d={"relative_permittivity":{"Conductive solid":2.},"relative_permeability":{"Conductive solid":1.},"frequency_hz":[6e9,7.5e9,8.5e9],"port_epsilon_r":1.,"port_mu_r":1.,"analytic_reference":True}
    return p,d
class Waveguide(unittest.TestCase):
    def test_cutoff_and_scattering(self):
        p,d=fixture(8);a=solve(p,d);p,d=fixture(16);b=solve(p,d)
        self.assertGreater(b["metrics"]["cutoff_grade"],a["metrics"]["cutoff_grade"])
        self.assertGreater(min(r["scattering_grade"] for r in b["history"]),95.)
        self.assertGreater(b["metrics"]["mode_assurance"],.99)
    def test_matched_and_multilayer(self):
        p,d=fixture();d["relative_permittivity"]["Conductive solid"]=1.;s=solve(p,d);self.assertLess(s["metrics"]["reflection_power"],1e-20);self.assertAlmostEqual(s["metrics"]["transmission_power"],1.)
        p["layers"].append(dict(p["layers"][0],name="Second"));d["relative_permittivity"]["Second"]=2.5;d["relative_permeability"]["Second"]=1.;d["analytic_reference"]=False;s=solve(p,d)
        self.assertAlmostEqual(s["metrics"]["reflection_power"]+s["metrics"]["transmission_power"],1.)
    def test_invalid_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"frequency_hz":[1e9]})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"waveguide","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
