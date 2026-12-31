import copy,math,unittest,tempfile,json,hashlib
from pathlib import Path
from scipy.constants import mu_0
from eda.eddy_current_project import solve
from eda.engineering_project import execute
from eda.simulation_project import DEFAULT
from eda.spec import ValidationError
def fixture(beta=128,n=20):
    p=copy.deepcopy(DEFAULT);p['mesh']=[n,2,2];p['analytic_reference']=False
    p['layers']=[p['layers'][0]];p['layers'][0]['sigma_s_m']=5.8e7
    f=beta/(2*math.pi*mu_0*5.8e7*p['width_m']**2)
    return p,dict(frequency_hz=f,relative_permeability=1.,drive_v_m=1.2,analytic_reference=True)
class EddyCurrent(unittest.TestCase):
    def test_refinement(self):
        p,d=fixture();a=solve(p,d);p['mesh']=[80,2,2];b=solve(p,d)
        self.assertGreater(b['analytic_references']['grade'],a['analytic_references']['grade'])
        self.assertGreater(b['analytic_references']['grade'],99.8)
        self.assertAlmostEqual(b['metrics']['joule_loss_w'],b['metrics']['boundary_power_w'],places=10)
    def test_scaling_and_frequency(self):
        for beta in (.5,2,8,32,512):
            p,d=fixture(beta,80);a=solve(p,d)
            self.assertGreater(a['analytic_references']['grade'],99.5)
            d['drive_v_m']*=2;b=solve(p,d)
            self.assertAlmostEqual(b['metrics']['joule_loss_w']/a['metrics']['joule_loss_w'],4.,places=10)
        d['drive_v_m']=0.;self.assertEqual(solve(p,d)['metrics']['joule_loss_w'],0.)
    def test_invalid_and_export(self):
        p,d=fixture(8,20)
        with self.assertRaises(ValidationError):solve(p,{**d,'frequency_hz':0.})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/'out';execute(dict(geometry={'kind':'embedded'},project=p,analysis='eddy_current',controls=d),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
