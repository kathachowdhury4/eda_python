import unittest, itertools, math
import numpy as np
from eda.models import MODELS
from eda.digital import NET,order,eval_net
from eda.mesh_solver import tetra_data,scalar_fem,scalar_result,elasticity,refine_edge,electrothermal_demo,run_mesh_operation
from eda.geometry import mesh
from eda.spec import ValidationError
class NewAlgorithms(unittest.TestCase):
    def test_steiner_rectangle(self):
        m=MODELS["D10-F05"]
        for a,b in [(2,5),(5,2),(3,3),(1,9)]:
            x=m.run({"terminals":[[0,0],[a,0],[0,b],[a,b]]})
            self.assertEqual(x["metrics"]["length"],a+b+min(a,b))
    def test_steiner_collinear(self):
        self.assertEqual(MODELS["D10-F05"].run({"terminals":[[i,0] for i in [1,5,7,9]]})["metrics"]["length"],8)
    def test_atpg_exhaustive_oracle(self):
        m=MODELS["D16-F16"]
        for s in NET["inputs"]+[g["id"] for g in NET["gates"]]:
            for stuck in (0,1):
                r=m.run({"fault_net":s,"stuck":stuck});truth=False
                for p in itertools.product((0,1),repeat=3):
                    vec=dict(zip(NET["inputs"],p));truth|=eval_net(NET,vec)!=eval_net(NET,vec,(s,stuck))
                self.assertEqual(r["metrics"]["detected"],truth)
    def test_atpg_redundant_fault(self):
        n={"inputs":["a"],"gates":[{"id":"b","op":"NOT","args":["a"]},{"id":"y","op":"OR","args":["a","b"]}],"outputs":["y"]}
        self.assertFalse(MODELS["D16-F16"].run({"net":n,"fault_net":"a","stuck":0})["metrics"]["detected"])
    def test_boost_reproducible(self):
        m=MODELS["D19-F08"];x=m.run();self.assertEqual(x,m.run());self.assertLess(x["metrics"]["train_rmse"],x["metrics"]["baseline_rmse"])
        np.testing.assert_allclose(x["predictions"],[.0625,1.9375])
class MeshTests(unittest.TestCase):
    def setUp(self):
        v,t,_,_,_,_=mesh(1.,1.,[dict(name="cube",thickness=1.,conductivity=1.)],2,2,2)
        self.v=v;self.t=t;self.low=np.where(v[:,2]==0)[0];self.high=np.where(v[:,2]==1)[0]
    def test_affine_patch_all_axes(self):
        v,t=self.v,self.t
        exact=300+2*v[:,0]-3*v[:,1]+5*v[:,2]
        exterior=np.flatnonzero(np.any((v==0)|(v==1),axis=1))
        out=scalar_result(v.tolist(),t.tolist(),2.,0.,[[int(i),float(exact[i])] for i in exterior])
        np.testing.assert_allclose(out["field"]["nodal_values"],exact,atol=1e-10)
    def test_robin_analytic(self):
        v,t=self.v,self.t
        *_,bnd=tetra_data(v,t)
        rb=[{"face":list(f),"h":2.,"ambient":400.} for f in bnd if np.all(v[list(f),2]==1)]
        out=scalar_result(v.tolist(),t.tolist(),2.,0.,[[int(i),300.] for i in self.low],rb)
        np.testing.assert_allclose(out["field"]["nodal_values"],300+50*v[:,2],atol=1e-10)
    def test_flux_analytic(self):
        v,t=self.v,self.t
        *_,bnd=tetra_data(v,t);fl=[{"face":list(f),"inward_flux":20.} for f in bnd if np.all(v[list(f),2]==1)]
        out=scalar_result(v.tolist(),t.tolist(),2.,0.,[[int(i),300.] for i in self.low],flux=fl)
        np.testing.assert_allclose(out["field"]["nodal_values"],300+10*v[:,2],atol=1e-10)
    def test_free_thermal_expansion(self):
        v,t=self.v,self.t
        fixed=[[0,i,0.] for i in range(3)]
        # Remove rigid rotation with enough compatible affine constraints.
        exact=1e-4*v
        for i in self.low:
            if i!=0:fixed.extend([[int(i),j,float(exact[i,j])] for j in range(3)])
        out=elasticity(v.tolist(),t.tolist(),1e9,.25,10.,1e-5,fixed)
        np.testing.assert_allclose(out["field"]["displacements_m"],exact,atol=1e-12);self.assertLess(out["metrics"]["max_von_mises_pa"],1e-6)
    def test_mesh_invalid(self):
        bad=self.t.copy();bad[0,1],bad[0,2]=bad[0,2],bad[0,1]
        with self.assertRaises(ValidationError):tetra_data(self.v,bad)
    def test_refinement_conforming(self):
        v,t=self.v,self.t
        q=refine_edge(v,t,np.arange(len(t)),0)
        self.assertGreater(q["metrics"]["refined_cells"],len(t));self.assertAlmostEqual(q["metrics"]["volume_m3"],1.)
        vv,tt,vol,gr,bnd=tetra_data(q["geometry"]["vertices_m"],q["geometry"]["tetrahedra"])
        for f in bnd:self.assertTrue(any(np.all(vv[list(f),axis]==value) for axis in range(3) for value in [0,1]))
    def test_coupled_power_and_scaling(self):
        a=electrothermal_demo(n=3,voltage=.1);b=electrothermal_demo(n=3,voltage=.2)
        self.assertAlmostEqual(a["electric"]["metrics"]["current_a"],6.)
        self.assertAlmostEqual(b["electric"]["metrics"]["joule_power_w"],4*a["electric"]["metrics"]["joule_power_w"])
        self.assertAlmostEqual(b["thermal"]["metrics"]["max_temperature_k"]-300,4*(a["thermal"]["metrics"]["max_temperature_k"]-300),places=7)
        self.assertAlmostEqual(b["mechanical"]["metrics"]["max_displacement_m"],4*a["mechanical"]["metrics"]["max_displacement_m"],places=10)
    def test_mesh_api_dispatch(self):
        a=run_mesh_operation("electrothermal",{"n":2,"voltage":.1})
        self.assertEqual(a["qualification"],"not_qualified");self.assertEqual(len(a["output_hash"]),64)
class Full3DFluidTests(unittest.TestCase):
    def test_abc_decay(self):
        from eda.fluid3d import navier_stokes_3d
        r=navier_stokes_3d(n=8);m=r["metrics"]
        self.assertLess(m["abc_relative_error"],1e-7)
        self.assertLess(m["divergence_linf"],1e-10)
        self.assertAlmostEqual(m["final_energy"],m["initial_energy"]*math.exp(-2*.05*.08),places=9)
    def test_nonlinear_taylor_green(self):
        from eda.fluid3d import navier_stokes_3d
        r=navier_stokes_3d(n=8,flow="taylor_green")
        self.assertLess(r["metrics"]["divergence_linf"],1e-10)
        self.assertLess(r["metrics"]["final_energy"],r["metrics"]["initial_energy"])
        self.assertGreater(np.std(np.asarray(r["field"]["velocity"])[:,2]),1e-8)
if __name__=="__main__":unittest.main()
