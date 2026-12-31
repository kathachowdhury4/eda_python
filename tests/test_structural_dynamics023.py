import unittest,copy
import numpy as np
from eda.structural_dynamics_project import solve
from eda.simulation_project import DEFAULT,prepare_project
from eda.spec import ValidationError
class Dynamics(unittest.TestCase):
    def fixture(self):
        p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,4];p["analytic_reference"]=False;p["layers"][0].update(young_pa=1e7,poisson=0.,alpha_per_k=0.)
        c=prepare_project(p);v=c["v"];u=np.zeros_like(v);u[:,2]=1e-6*np.sin(np.pi*v[:,2]/(.002*2));n=len(v)
        d=dict(density_kg_m3={"Conductive solid":1000.},dt_s=1e-6,load_scale=[0.]*81,mass_damping_per_s=0.,stiffness_damping_s=0.,initial_displacement_m=u.tolist(),initial_velocity_m_s=np.zeros_like(u).tolist())
        return p,d
    def test_free_vibration_energy(self):
        p,d=self.fixture();s=solve(p,d);h=s["history"];e=h[0]["energy_j"];self.assertGreater(e,0.)
        self.assertLess(max(abs(x["energy_j"]/e-1) for x in h),1e-9)
        self.assertLess(min(x["peak_displacement_m"] for x in h),h[0]["peak_displacement_m"]*.2)
    def test_axial_frequency_independent(self):
        p,d=self.fixture();p["mesh"]=[2,2,12]
        v=prepare_project(p)["v"];u=np.zeros_like(v);u[:,2]=1e-6*np.sin(np.pi*v[:,2]/(.002*2))
        d["initial_displacement_m"]=u.tolist();d["initial_velocity_m_s"]=np.zeros_like(v).tolist();d["load_scale"]=[0.]*11
        s=solve(p,d);expected=1e-6*np.cos(np.pi/(2*.002)*np.sqrt(1e7/1000.)*1e-5)
        grade=100*(1-abs(s["metrics"]["peak_displacement_m"]-expected)/expected)
        self.assertGreaterEqual(grade,95)
    def test_damped_and_forced(self):
        p,d=self.fixture();d["mass_damping_per_s"]=5000.;s=solve(p,d)
        self.assertLess(s["history"][-1]["energy_j"],s["history"][0]["energy_j"])
        p["traction_pa"]={"z_max":[0.,0.,1000.]};d["load_scale"]=[i/80 for i in range(81)];s=solve(p,d);self.assertGreater(s["metrics"]["external_work_j"],0.)
    def test_zero_and_invalid(self):
        p,d=self.fixture();d["initial_displacement_m"]=d["initial_velocity_m_s"];s=solve(p,d);self.assertEqual(s["metrics"]["energy_j"],0.)
        with self.assertRaises(ValidationError):solve(p,{**d,"mass_damping_per_s":-1})
