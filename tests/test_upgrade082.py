import copy,json,tempfile,time,unittest
from pathlib import Path
import numpy as np
from scipy import sparse
from fastapi.testclient import TestClient
from eda.upgrade082.geometry import tessellate,refine
from eda.upgrade082.mhd import DEFAULT,Electrical
from eda.upgrade081.tetra_runtime import build
from eda.upgrade082.parallel import solve
from eda.upgrade081.runtime import execute
from eda.upgrade081.audit import audit
from eda.upgrade082.visual import surface,texture
class Test082(unittest.TestCase):
    def test_closed_mesh_and_refinement(self):
        v=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]]
        t=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]]
        mesh,stats=tessellate(v,t,[3,3,3]);self.assertAlmostEqual(stats["mesh_volume_m3"],1)
        g,T,parents=refine(mesh["nodes_m"],mesh["tets"],np.arange(len(mesh["tets"])),.1);self.assertGreater(len(T),len(mesh["tets"]))
        with self.assertRaises(Exception):tessellate(v,t[:-1],[3,3,3])
    def test_electric(self):
        p=copy.deepcopy(DEFAULT);m=build(p["mesh"]);e=Electrical(m);V=p["voltage_V"];L=p["mesh"]["size_m"][2]
        phi,J,Q,r=e.solve(np.full(m.n_cells,10.),np.zeros((m.n_cells,3)),np.zeros(3),V)
        self.assertTrue(np.allclose(phi,V*(1-m.nodes[:,2]/L),atol=1e-10));self.assertLess(r["electric_work_balance"],1e-8)
    def test_coupled(self):
        p=copy.deepcopy(DEFAULT);p["steps"]=2
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)/"coupled";s=execute({"engine":"mhd","parameters":p},root);self.assertEqual(s["status"],"completed",s)
            self.assertEqual(audit(root)["verified_frames"],2);self.assertLess(s["latest"]["metrics"]["thermal_balance"],.01)
            self.assertIn("time_s",s["latest"])
    def test_parallel(self):
        A=sparse.diags([-1.,2.,-1.],[-1,0,1],shape=(50,50));b=np.arange(50,dtype=float);x,stats=solve(A,b)
        self.assertLess(stats["true_relative_residual"],2e-9)
        with self.assertRaises(Exception):solve(A+ sparse.diags([1.],[1],shape=A.shape),b)
    def test_visual(self):
        with tempfile.TemporaryDirectory() as d:
            q=np.linspace(0,1,6);x,y,z=np.meshgrid(q,q,q,indexing="ij");f=Path(d)/"f.npz";np.savez(f,axis_x=q,axis_y=q,axis_z=q,active=np.ones_like(x,bool),potential=x)
            iso=surface(f,None,"potential",.4);self.assertGreater(len(iso["triangles"]),0);self.assertLess(np.max(np.abs(np.asarray(iso["vertices"])[:,0]-.4)),1e-6)
            self.assertEqual(texture(f,None,"potential",12)["dimension"],12)
if __name__=="__main__":unittest.main()
