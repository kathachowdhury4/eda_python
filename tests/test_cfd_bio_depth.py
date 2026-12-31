import unittest
import numpy as np
from eda.cfd_bio_bridge import microchannel,dopant_diffusion,diffusion_depth,bio_cad_scene,centre_mesh
from eda.solver_depth import DepthBudget,refine_until_verified
from eda.viewer import scene
from eda.errors import ValidationError

class TestCfdAndBio(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfd=microchannel();cls.bio=dopant_diffusion()
    def test_cfd_volume_balance(self):
        self.assertLess(self.cfd["metrics"]["volume_balance"],.01)
        self.assertAlmostEqual(self.cfd["metrics"]["time"],.12)
        self.assertGreater(self.cfd["metrics"]["pressure_drop"],0)
    def test_original_solver_viewer_fields(self):
        s=scene("Cooling","CFD-PORT-01",self.cfd,self.cfd["scope"])
        self.assertEqual(len(s["fields"]),3);self.assertGreater(len(s["streamlines"]),0)
        self.assertEqual(len(s["vectors"]),1);self.assertGreater(len(s["frames"]),1)
        self.assertTrue(np.isfinite(s["fields"][1]["values"]).all())
    def test_bio_manufactured(self):
        self.assertLess(self.bio["metrics"]["max_absolute_error"],.014)
        self.assertLess(self.bio["metrics"]["relative_mass_error"],1e-7)
        self.assertEqual(len(self.bio["frames"]),9)
    def test_depth_gate(self):
        r=diffusion_depth()
        self.assertEqual(r["status"],"verified_reference")
        self.assertEqual(r["resolution"],16)
        self.assertLess(r["evidence"][-1]["error"],r["evidence"][0]["error"])
    def test_depth_rejects(self):
        r=refine_until_verified(lambda n:{"value":n},lambda x:.1,DepthBudget((2,4,8),.01,60.))
        self.assertEqual(r["status"],"blocked_unverified");self.assertIsNone(r["result"])
    def test_rejected_invalid_budget(self):
        with self.assertRaises(ValidationError):DepthBudget((8,4),.01,60)
    def test_cad_volume_inertia(self):
        p=bio_cad_scene()["metrics"]
        self.assertAlmostEqual(p["volume_m3"],.012*.008*.0007)
        self.assertAlmostEqual(p["mass_kg"],2330*.012*.008*.0007)
        self.assertTrue(np.all(np.array(p["principal_moments"])>0))
    def test_dry_cells_excluded(self):
        axes=[np.arange(4.)]*3;wet=np.ones((4,4,4),bool);wet[0,:,:]=False
        v,t,k=centre_mesh(axes,wet)
        self.assertTrue((v[:,0]>=1).all());self.assertTrue((np.linalg.det(v[t[:,1:]]-v[t[:,0:1]])>0).all())

if __name__=="__main__":unittest.main()
