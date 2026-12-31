import copy,math,unittest,tempfile,json,hashlib
from pathlib import Path
import numpy as np
from eda.simulation_project import DEFAULT,FACES
from eda.nonlinear_structural_project import solve_nonlinear
from eda.coupled_nonlinear_project import solve,export
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p.update(mesh=[2,2,2],temperature_k={},analytic_reference=False,voltage_v={"x_min":0.,"x_max":.4},clamp_faces=list(FACES))
    p["layers"][0].update(young_pa=1e8,poisson=.25,alpha_per_k=1e-4)
    d={"duration_step_s":.025,"voltage_scale":[1.]*40,"initial_temperature_k":300.,"materials":{"Conductive solid":{"volumetric_heat_capacity_j_m3k":1e6,"resistivity_temp_coeff_per_k":.004}},"coupling_tolerance_k":1e-7,"max_iterations":40,"relaxation":1.,"analytic_adiabatic_reference":True}
    m={"load_steps":4,"max_iterations":20,"relative_force_tolerance":1e-8,"prescribed_displacement_m":{},"analytic_uniaxial_reference":False}
    return p,d,m
class Coupled(unittest.TestCase):
    def test_confined_thermal_closed_form(self):
        p,d,m=fixture();s=solve(p,d,m);me=s["nonlinear_mechanical"];te=s["electrothermal"]
        theta=te["metrics"]["max_temperature_k"]-300.;a=1+1e-4*theta;E=1e8;mu=E/2.5;lam=E*.25/(1.25*.5)
        expected=mu/a**2-3*lam*math.log(a)-mu
        # F=I, P=P_e/a and J=1. Independent hydrostatic solution.
        actual=np.array(me["cell_cauchy_stress_pa"]);np.testing.assert_allclose(actual,np.broadcast_to(expected*np.eye(3),actual.shape),rtol=1e-7,atol=1e-5)
        self.assertLess(me["metrics"]["max_displacement_m"],1e-12)
        self.assertLess(me["metrics"]["max_von_mises_pa"],1e-5)
        self.assertGreater(te["analytic_references"]["temperature_rise"]["grade"],99.)
    def test_invalid_temperature(self):
        p,d,m=fixture()
        with self.assertRaises(ValidationError):solve_nonlinear(p,m,[300.])
    def test_export(self):
        p,d,m=fixture();d["voltage_scale"]=[1.]*4
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"run";s=export(p,d,m,out)
            for f,h in json.loads((out/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((out/f).read_bytes()).hexdigest(),h)
