import copy,unittest,tempfile,json,hashlib,math
from pathlib import Path
import numpy as np
from eda.rounded_rectangle_mesh import build,verification
from eda.cylindrical_mesh import fixture
from eda.engineering_project import execute,compile_geometry
from eda.mesh_solver import scalar_fem
from eda.spec import ValidationError
class RoundedRectangle(unittest.TestCase):
    def test_independent_volume_and_refinement(self):
        grades=[]
        for n in (2,4,8,16):
            args=(.006,.004,.002,.0015,n);m=build(*args,2,3,["a"]*3);r=verification(m,*args);grades.append(r["volume_grade"])
            self.assertAlmostEqual(r["exact_cad_volume_m3"],(.006*.004-(4-math.pi)*.0015**2)*.002)
        self.assertGreater(grades[-1],99.9);self.assertGreater(grades[-1],grades[0])
    def test_affine_field(self):
        args=(.006,.004,.002,.001,8);m=build(*args,2,3,["a"]*3);v=np.asarray(m["vertices_m"]);ids={i for fs in m["boundary_groups"].values() for f in fs for i in f}
        _,_,vol,u,rr,err,grad,_=scalar_fem(v,m["tetrahedra"],3.,0.,[[i,v[i,2]/.002] for i in sorted(ids)])
        np.testing.assert_allclose(u,v[:,2]/.002,atol=1e-11)
        exact=3.*(.006*.004-(4-math.pi)*.001**2)/.002
        self.assertGreater(100*(1-abs(3*vol@np.sum(grad**2,axis=1)/exact-1)),99.)
    def test_bad_and_export(self):
        with self.assertRaises(ValidationError):build(.006,.004,.002,.002,8,2,3,["a"]*3)
        p=fixture(n=16);del p["imported_mesh"]
        g={"kind":"rounded_rectangle","width_m":.006,"depth_m":.004,"height_m":.002,"fillet_radius_m":.001,"corner_segments":8,"radial":2,"axial":3,"axial_materials":["solid"]*3,"minimum_geometry_grade":99.}
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"out";s=execute({"geometry":g,"project":p,"analysis":"steady","controls":{}},dest)
            self.assertGreater(s["metrics"]["joule_power_w"],0.)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
