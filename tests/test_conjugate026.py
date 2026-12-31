import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.engineering_project import execute
from eda.simulation_project import DEFAULT
from eda.conjugate_cooling_project import solve
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[8,2,2];p["analytic_reference"]=False;p["temperature_k"]={"x_min":300.};p["layers"][0].update(heat_w_m3=1e6,k_w_mk=10.)
    return p,{"velocity_x_m_s":{"Conductive solid":.002},"volumetric_heat_capacity_j_m3k":{"Conductive solid":2e6},"analytic_plug_reference":True}
class Conjugate(unittest.TestCase):
    def test_reference(self):
        p,d=fixture();r=solve(p,d);self.assertGreater(r["analytic_references"]["grade"],95.)
        self.assertGreater(r["metrics"]["advective_heat_removal_w"],0.)
        d["velocity_x_m_s"]["Conductive solid"]=0.;p["mesh"]=[16,2,2];r=solve(p,d);self.assertGreater(r["analytic_references"]["grade"],99.)
    def test_conjugate_and_refine(self):
        p,d=fixture();p["layers"].append(dict(p["layers"][0],name="Fluid",k_w_mk=1.,heat_w_m3=0.));d["velocity_x_m_s"]={"Conductive solid":0.,"Fluid":.0005};d["volumetric_heat_capacity_j_m3k"]["Fluid"]=2e6;d["analytic_plug_reference"]=False
        a=solve(p,d);p["mesh"]=[12,3,3];b=solve(p,d)
        self.assertGreater(b["metrics"]["advective_heat_removal_w"],0.);self.assertLess(b["metrics"]["energy_balance_error_w"],1e-8)
        self.assertLess(abs(a["metrics"]["maximum_temperature_k"]-b["metrics"]["maximum_temperature_k"]),.07)
    def test_invalid(self):
        p,d=fixture();d["velocity_x_m_s"]["Conductive solid"]=10.
        with self.assertRaises(ValidationError):solve(p,d)

    def test_export(self):
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"conjugate_cooling","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
