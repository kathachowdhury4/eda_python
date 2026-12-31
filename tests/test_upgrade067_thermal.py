import unittest,math
import numpy as np
from eda.upgrade067.thermal import solve,from_interconnect,viewer
from eda.upgrade067.routed_compiler import execute
from eda.upgrade067.interconnect import analyze_grid
class ThermalTests(unittest.TestCase):
    def test_single_cell_analytic(self):
        q=np.array([[[12.]]]);r=solve((1,1,1),(1.,1.,1.),2.,q,300.)
        # Six boundary faces, each conductance 2kA/dx=4 W/K.
        self.assertAlmostEqual(r['maximum_rise_k'],0.5,places=10)
        self.assertLess(r['energy_balance_relative'],1e-10)
    def test_symmetry_and_linearity(self):
        q=np.zeros((5,5,5));q[2,2,2]=1.;a=solve(q.shape,(1.,1.,1.),1.,q);b=solve(q.shape,(1.,1.,1.),2.,q)
        t=np.array(a['temperature_rise_k'])
        self.assertTrue(np.allclose(t,t[::-1,:,:],atol=1e-12));self.assertTrue(np.allclose(t,np.array(b['temperature_rise_k'])*2))
    def test_routed_heat(self):
        net={'inputs':['a','b'],'gates':[{'id':'y','op':'AND','args':['a','b']}],'outputs':['y']}
        routed=execute(net);rc=analyze_grid(routed,steps=60)
        for n in rc['nets'].values():self.assertLess(abs(n['transient']['energy_balance_error_j']),1e-18)
        r=from_interconnect(routed,rc,switching_events_per_s=1e8)
        self.assertGreater(r['input_power_w'],0);self.assertLess(r['energy_balance_relative'],1e-7)
        self.assertIn('Routed interconnect 3D thermal field',viewer(r))
if __name__=='__main__':unittest.main()
