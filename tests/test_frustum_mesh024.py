import math,unittest,tempfile,json,hashlib
from pathlib import Path
import numpy as np
from eda.frustum_mesh import frustum,verification
from eda.mesh_solver import scalar_fem
from eda.engineering_project import execute,compile_geometry
from eda.cylindrical_mesh import fixture
from eda.spec import ValidationError
class Frustum(unittest.TestCase):
    def test_volume_and_refinement(self):
        for a,b in [(.002,.001),(.001,.002),(.002,.002)]:
            for r in (0.,.4):
                grades=[]
                for n in (8,16,32):
                    m=frustum(a,b,.003,n,2,3,["solid"]*3,r);g=verification(m,a,b,.003,r);grades.append(g["volume_grade"])
                    expected=100*n*math.sin(2*math.pi/n)/(2*math.pi);self.assertAlmostEqual(g["volume_grade"],expected,places=10)
                self.assertGreater(grades[-1],99.);self.assertGreater(grades[-1],grades[0])
    def test_affine_field(self):
        m=frustum(.002,.001,.003,32,2,3,["solid"]*3,.4);v=np.asarray(m["vertices_m"])
        ids=sorted({i for fs in m["boundary_groups"].values() for f in fs for i in f});bc=[[i,float(v[i,2]/.003)] for i in ids]
        _,_,vol,y,reaction,err,grad,_=scalar_fem(v,m["tetrahedra"],2.,0.,bc)
        np.testing.assert_allclose(y,v[:,2]/.003,atol=1e-12)
        power=float(vol@(2.*(grad**2).sum(axis=1)));expected=2.*math.pi*.003*(.002**2+.002*.001+.001**2)/3*(1-.4**2)/.003**2
        self.assertGreater(100*(1-abs(power/expected-1)),99.)
        self.assertAlmostEqual(reaction.sum(),0.,places=12)
    def test_invalid_and_step(self):
        with self.assertRaises(ValidationError):frustum(.002,0.,.003,32,2,3,["solid"]*3)
        p=fixture(n=16);del p["imported_mesh"]
        s={"geometry":{"kind":"frustum","bottom_radius_m":.002,"top_radius_m":.001,"height_m":.003,"inner_ratio":.4,"angular":32,"radial":2,"axial":3,"axial_materials":["solid"]*3,"minimum_geometry_grade":99.},"project":p,"analysis":"steady","controls":{}}
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"demo";out=execute(s,dest);self.assertGreater(out["metrics"]["joule_power_w"],0.)
            for n,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/n).read_bytes()).hexdigest(),h)
        s["geometry"]["angular"]=8
        with self.assertRaises(ValidationError):compile_geometry(s)
