"""Independent extra acceptance cases for existing production paths."""
import copy,math,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT,solve_project,write_project
from eda.engineering_project import execute
from eda.spec import ValidationError
class ExistingQualification(unittest.TestCase):
    def test_robin_series_analytic(self):
        p=copy.deepcopy(DEFAULT);p['analytic_reference']=False;p['voltage_v']={'x_min':0.,'x_max':0.};p['temperature_k']={'z_min':360.};p['convection']={'z_max':{'h_w_m2k':1800.,'ambient_k':300.}}
        A=p['width_m']*p['depth_m'];L=p['layers'][0]['thickness_m'];k=p['layers'][0]['k_w_mk']
        for n,h in ((2,1800.),(5,2400.)):
            p['mesh']=[n,n,n];p['convection']['z_max']['h_w_m2k']=h
            r=solve_project(p);expected=A*60/(L/k+1/h)
            self.assertAlmostEqual(r['metrics']['convection_out_w']/expected,1.,places=8)
            self.assertLess(r['verification']['heat_balance_relative_error'],1e-7)
        bad=copy.deepcopy(p);bad['convection']['z_max']['h_w_m2k']=-2.
        with self.assertRaises(ValidationError):solve_project(bad)
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/'out';execute(dict(geometry={'kind':'embedded'},project=p,analysis='steady',controls={}),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
    def test_dc_scaling_and_refinement(self):
        p=copy.deepcopy(DEFAULT);p['analytic_reference']=True
        for n,V in ((2,.05),(4,.15)):
            p['mesh']=[n,n,n];p['voltage_v']={'x_min':0.,'x_max':V};r=solve_project(p)
            exact=p['layers'][0]['sigma_s_m']*p['depth_m']*p['layers'][0]['thickness_m']/p['width_m']*V*V
            self.assertAlmostEqual(r['metrics']['joule_power_w']/exact,1.,places=8)
            self.assertGreaterEqual(min(ref['grade'] for ref in r['analytic_references'].values() if ref['grade'] is not None),95.)
    def test_linear_mechanics_scaling(self):
        p=copy.deepcopy(DEFAULT);p['voltage_v']={'x_min':0.,'x_max':0.};p['layers'][0].update(alpha_per_k=0.,poisson=0.);L=p['layers'][0]['thickness_m'];E=p['layers'][0]['young_pa']
        for n,stress in ((2,1.7e6),(4,2.3e6)):
            p['mesh']=[n,n,n];p['traction_pa']={'z_max':[0.,0.,stress]};r=solve_project(p)
            self.assertAlmostEqual(r['metrics']['max_displacement_m']/(L*stress/E),1.,places=8)
            self.assertGreaterEqual(r['analytic_references']['uniaxial_von_mises']['grade'],95.)
