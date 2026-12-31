import unittest,math
import numpy as np
from eda.geometry import mesh
from eda.enterprise_fem import transient_heat,nonlinear_electrothermal,structural_modes,adaptive_heat
from eda.mesh_solver import run_mesh_operation
from eda.spec import ValidationError
class EnterpriseFEMTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.v,cls.t,*_=mesh(1.,1.,[dict(name="test",thickness=1.,conductivity=1.)],2,2,2)
        cls.low=np.flatnonzero(cls.v[:,2]==0);cls.high=np.flatnonzero(cls.v[:,2]==1)
        cls.bc=[[int(i),300.] for i in cls.low]+[[int(i),400.] for i in cls.high]
        cls.fixed=[[int(i),j] for i in cls.low for j in range(3)]
    def test_transient_insulated_energy(self):
        r=transient_heat(self.v,self.t,2.,5.,10.,300.,[],dt=.05,steps=5)
        np.testing.assert_allclose(r["field"]["nodal_values"],300.5,atol=1e-10)
        self.assertAlmostEqual(r["metrics"]["thermal_energy_change_j"],2.5,places=9)
    def test_transient_constant_solution(self):
        r=transient_heat(self.v,self.t,2.,5.,0.,300.,[[int(i),300.] for i in self.low],dt=.1,steps=3)
        np.testing.assert_allclose(r["field"]["nodal_values"],300.,atol=1e-10)
    def test_nonlinear_feedback(self):
        a=nonlinear_electrothermal(n=3,tcr=0.);b=nonlinear_electrothermal(n=3,tcr=.003)
        self.assertLess(b["metrics"]["current_a"],a["metrics"]["current_a"])
        self.assertLess(b["metrics"]["max_temperature_k"],a["metrics"]["max_temperature_k"])
        self.assertLess(b["metrics"]["power_balance_w"],1e-10)
    def test_nonlinear_fail_closed(self):
        with self.assertRaises(ValidationError):nonlinear_electrothermal(n=2,max_iter=1,tol=1e-12)
    def test_eigen_scaling_and_residual(self):
        a=structural_modes(self.v,self.t,1e9,.25,1000.,self.fixed,modes=3)
        b=structural_modes(self.v,self.t,4e9,.25,1000.,self.fixed,modes=3)
        np.testing.assert_allclose(np.array(a["series"]["frequency_hz"])*2,b["series"]["frequency_hz"],rtol=1e-8)
        self.assertLess(a["metrics"]["max_relative_residual"],1e-8)
    def test_adaptivity_linear_patch(self):
        r=adaptive_heat(self.v,self.t,2.,0.,self.bc,4);v=np.asarray(r["geometry"]["vertices_m"])
        self.assertGreater(r["metrics"]["cells"],len(self.t))
        np.testing.assert_allclose(r["field"]["nodal_values"],300+100*v[:,2],atol=1e-9)
    def test_dispatch(self):
        r=run_mesh_operation("nonlinear_electrothermal",{"n":2})
        self.assertEqual(r["qualification"],"not_qualified")
if __name__=="__main__":unittest.main()
