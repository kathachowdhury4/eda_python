import unittest,tempfile,json,hashlib
from pathlib import Path
import numpy as np
from eda.polygon_extrusion_mesh import build,verification
from eda.cylindrical_mesh import fixture
from eda.engineering_project import execute
from eda.spec import ValidationError
outer=[[0.,0.],[.004,0.],[.004,.004],[.002,.004],[.002,.002],[0.,.002]]
hole=[[.0025,.0005],[.0035,.0005],[.0035,.0015],[.0025,.0015]]
class PolygonExtrusion(unittest.TestCase):
    def test_net_area_holes_and_refinement(self):
        for r in (0,1,2):
            m=build(outer,[hole],.002,r,3,["a","b","b"]);v=verification(m,outer,[hole],.002)
            self.assertAlmostEqual(v["exact_planar_area_m2"],11e-6,places=13);self.assertGreater(v["volume_grade"],99.99);self.assertTrue(m["boundary_groups"]["hole_1"])
    def test_affine_multiphysics_and_export(self):
        p=fixture(n=16);del p["imported_mesh"];g={"kind":"polygon_extrusion","outer_m":outer,"holes_m":[hole],"height_m":.002,"refinement":1,"axial":3,"axial_materials":["solid"]*3,"minimum_geometry_grade":99.}
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";s=execute({"geometry":g,"project":p,"analysis":"steady","controls":{}},dest)
            exact=20000*.1**2*11e-6/.002;self.assertAlmostEqual(s["metrics"]["joule_power_w"],exact,places=9)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
    def test_bad_ring(self):
        with self.assertRaises(ValidationError):build([[0.,0.],[0.,0.],[1.,1.]],[],.002,1,2,["a","a"])
