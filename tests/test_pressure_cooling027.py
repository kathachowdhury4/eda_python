import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.engineering_project import execute
from eda.simulation_project import DEFAULT
from eda.pressure_cooling_project import solve
from eda.spec import ValidationError

def fixture():
    p=copy.deepcopy(DEFAULT);p['mesh']=[4,14,10];p['temperature_k']={'x_min':300.};p['analytic_reference']=False
    p['layers'][0].update(k_w_mk=10.,heat_w_m3=1e6,thickness_m=.001)
    p['layers'].append(dict(p['layers'][0],name='Fluid',thickness_m=.002,k_w_mk=2.,heat_w_m3=0.))
    d=dict(fluid_material='Fluid',dynamic_viscosity_pa_s=.001,density_kg_m3=1000.,pressure_gradient_pa_m=.2,volumetric_heat_capacity_j_m3k=2e6,analytic_momentum_reference=True)
    return p,d

class PressureCooling(unittest.TestCase):
    def test_flow_reference_and_mesh(self):
        p,d=fixture();a=solve(p,d);p['mesh']=[6,16,12];b=solve(p,d)
        self.assertGreater(b['analytic_references']['momentum_grade'],a['analytic_references']['momentum_grade'])
        self.assertGreater(b['analytic_references']['momentum_grade'],98.)
        self.assertLess(abs(a['metrics']['maximum_temperature_k']-b['metrics']['maximum_temperature_k']),.01)
        self.assertGreater(b['metrics']['advective_heat_removal_w'],0.)
        self.assertLess(b['metrics']['energy_balance_error_w'],1e-9)
        self.assertLess(b['metrics']['interface_residual_w'],1e-9)
    def test_zero_flow_uniform_thermal(self):
        p,d=fixture();p['mesh']=[16,3,3]
        for l in p['layers']:l.update(k_w_mk=10.,heat_w_m3=1e6)
        d['pressure_gradient_pa_m']=0.;r=solve(p,d)
        self.assertEqual(r['metrics']['volume_flow_m3_s'],0.)
        self.assertEqual(r['metrics']['advective_heat_removal_w'],0.)
        self.assertGreater(r['analytic_references']['temperature_grade'],99.)
    def test_velocity_scaling_and_invalid(self):
        p,d=fixture();a=solve(p,d);d['pressure_gradient_pa_m']*=2;b=solve(p,d)
        self.assertAlmostEqual(b['metrics']['volume_flow_m3_s']/a['metrics']['volume_flow_m3_s'],2.,places=8)
        self.assertLess(b['metrics']['maximum_temperature_k'],a['metrics']['maximum_temperature_k'])
        with self.assertRaises(ValidationError):solve(p,{**d,'dynamic_viscosity_pa_s':0.})
        with self.assertRaises(ValidationError):solve(p,{**d,'pressure_gradient_pa_m':10e6})

    def test_export(self):
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/'out';execute(dict(geometry={'kind':'embedded'},project=p,analysis='pressure_cooling',controls=d),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
