import unittest,tempfile,hashlib,json
from pathlib import Path
from eda.cylindrical_mesh import fixture
from eda.engineering_project import execute,compile_geometry
from eda.spec import ValidationError
def fixture_spec():
    p=fixture(n=16);del p["imported_mesh"]
    return {"geometry":{"kind":"annulus","radius_m":.002,"inner_radius_m":.0005,"height_m":.004,"angular":32,"radial":2,"axial":4,"axial_materials":["solid"]*4,"minimum_geometry_grade":99.},"project":p,"analysis":"electrostatic","controls":{"permittivity":{"solid":4.},"ports":{"a":["z_min"],"b":["z_max"]},"voltages":{"a":0.,"b":1.}}}
class Engineering(unittest.TestCase):
    def test_geometry_gate(self):
        s=fixture_spec();p,g=compile_geometry(s);self.assertGreater(g["volume_grade"],99.)
        s["geometry"]["angular"]=8
        with self.assertRaises(ValidationError):compile_geometry(s)
    def test_end_to_end(self):
        s=fixture_spec()
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"run";result=execute(s,out);self.assertGreater(result["energy_j"],0.)
            self.assertTrue((out/"geometry.step").is_file())
            for f,h in json.loads((out/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((out/f).read_bytes()).hexdigest(),h)
