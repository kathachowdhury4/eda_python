import unittest,math
from eda.upgrade067.interconnect import extract,solve,elmore,analyze_grid
from eda.upgrade067.routed_compiler import execute,RESEARCH_RULES
from eda.upgrade067.geometry import make_geometry,viewer
class InterconnectTests(unittest.TestCase):
    def test_single_RC_limit(self):
        # One resistor + source resistor and known capacitor. Independent exact exponential.
        n={'nodes':[[0,0,0],[1,0,0]],'resistors':[(0,1,50.)],'capacitance_f':[0.,1e-12],'source':0,'loads':[1]}
        r=solve(n,driver_resistance_ohm=50.,voltage_v=1.,duration_s=5e-10,steps=1000)
        exact=1-math.exp(-5)
        self.assertLess(abs(r['load_delays'][0]['voltage_final_v']-exact),1e-4)
        self.assertAlmostEqual(elmore(n,50.)['loads'][0]['elmore_s'],100e-12,places=16)
        self.assertLess(r['max_kcl_residual_a'],1e-10)
    def test_extract_route(self):
        net={'inputs':['a','b'],'gates':[{'id':'y','op':'AND','args':['a','b']}],'outputs':['y']}
        routed=execute(net);result=analyze_grid(routed,steps=30)
        self.assertEqual(len(result['nets']),3)
        for name,r in result['nets'].items():
            self.assertGreater(r['extraction']['total_conductor_resistance_ohm'],0)
            self.assertLess(r['transient']['max_kcl_residual_a'],1e-10)
        geometry=make_geometry(routed)
        self.assertGreater(len(geometry['geometry']['surface_triangles']),0)
        self.assertIn('Compiler linked routed-grid geometry',viewer(routed))
if __name__=='__main__':unittest.main()
