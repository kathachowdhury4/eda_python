import math,unittest,copy
import numpy as np
from scipy.constants import epsilon_0
from eda.simulation_project import DEFAULT
from eda.cylindrical_mesh import fixture,build
from eda.electrostatic_project import solve
from eda.spec import ValidationError
PORTS={"ground":["z_min"],"signal":["z_max"]};V={"ground":0.,"signal":2.}
class Electrostatic(unittest.TestCase):
    def test_plate_and_series(self):
        p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,4];p["layers"].append({**p["layers"][0],"name":"dielectric2","thickness_m":.001})
        s=solve(p,{"Conductive solid":3.,"dielectric2":6.},PORTS,V)
        C=epsilon_0*.004*.004/(.002/3+.001/6)
        np.testing.assert_allclose(s["maxwell_capacitance_f"],np.array([[C,-C],[-C,C]]),rtol=1e-10,atol=1e-24)
        self.assertAlmostEqual(s["energy_j"]/(2*C),1.,places=10)
    def test_annular_capacitor(self):
        r=.0005;R=.002;H=.004;p=fixture(R,H,32,2,4,r)
        s=solve(p,{"solid":4.},PORTS,V)
        expected=epsilon_0*4*math.pi*(R*R-r*r)/H
        self.assertGreater(100*(1-abs(s["maxwell_capacitance_f"][1][1]/expected-1)),99.)
        self.assertLess(abs(s["charge_balance_c"]),1e-22)
    def test_three_electrodes(self):
        # A disconnected third electrode is not allowed to overlap the same corner nodes.
        # Split the exterior vertical faces into two isolated patches with unused gap facets.
        p=fixture(n=16,radial=2,axial=4)
        mesh=p["imported_mesh"];v=mesh["vertices_m"];outer=mesh["boundary_groups"].pop("outer")
        mid=[f for f in outer if all(.0009<=v[i][2]<=.0031 for i in f)]
        mesh["boundary_groups"]["mid"]=mid;mesh["boundary_groups"]["outer"]=[f for f in outer if f not in mid]
        s=solve(p,{"solid":2.},{**PORTS,"guard":["mid"]},{**V,"guard":1.})
        C=np.array(s["maxwell_capacitance_f"]);self.assertEqual(C.shape,(3,3));self.assertLess(np.max(np.abs(C-C.T)),1e-22)
        self.assertLess(abs(np.array(s["charge_c"]).sum()),1e-22)
    def test_zero_and_reject(self):
        p=fixture(n=16);s=solve(p,{"solid":4.},PORTS,{"ground":0.,"signal":0.})
        self.assertEqual(s["energy_j"],0.);self.assertEqual(s["charge_c"],[0.,0.])
        with self.assertRaises(ValidationError):solve(p,{"solid":4.},{"ground":["z_min"],"signal":["outer"]},V)
        with self.assertRaises(ValidationError):solve(p,{"solid":-1.},PORTS,V)
