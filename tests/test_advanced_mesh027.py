import copy,unittest,tempfile,json,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.advanced_mesh_project import anisotropic,adaptive,hexa
from eda.engineering_project import execute
from eda.spec import ValidationError
class MeshProject(unittest.TestCase):
    def test_tensor_affine_variants(self):
        p=copy.deepcopy(DEFAULT);p['mesh']=[3,3,3];p['temperature_k']={};p['analytic_reference']=False
        d=dict(conductivity_tensors_w_mk={'Conductive solid':[[5,1,0],[1,3,.2],[0,.2,2]]},affine_boundary=dict(origin_k=300.,gradient_k_m=[170.,-80.,120.]),analytic_reference=True)
        for n in (2,4):
            p['mesh']=[n,n,n];r=anisotropic(p,d);self.assertGreater(r['analytic_references']['grade'],99.99);self.assertLess(r['analytic_references']['flux_error_w_m2'],1e-6)
        d['conductivity_tensors_w_mk']['Conductive solid'][0][0]=-5
        with self.assertRaises(ValidationError):anisotropic(p,d)
    def test_adaptive_patch(self):
        p=copy.deepcopy(DEFAULT);p['mesh']=[2,2,2];p['temperature_k']={'x_min':300.,'x_max':315.};p['analytic_reference']=False
        a=adaptive(p,dict(refinement_steps=0,analytic_reference=True));b=adaptive(p,dict(refinement_steps=5,analytic_reference=True))
        self.assertGreater(b['metrics']['cells'],a['metrics']['cells']);self.assertGreater(b['analytic_references']['grade'],99.99)
        self.assertLess(b['metrics']['free_residual_w'],1e-8)
        with self.assertRaises(ValidationError):adaptive(p,dict(refinement_steps=21,analytic_reference=True))
    def test_brick_multilayer_and_refinement(self):
        p=copy.deepcopy(DEFAULT);p['mesh']=[2,2,2];p['temperature_k']={'z_min':300.,'z_max':340.};p['analytic_reference']=False;p['layers'].append(dict(p['layers'][0],name='other',k_w_mk=7.,thickness_m=.001))
        d=dict(analytic_reference=True);a=hexa(p,d);p['mesh']=[4,3,3];b=hexa(p,d)
        for r in (a,b):
            self.assertGreater(r['analytic_references']['grade'],99.99);self.assertGreater(r['metrics']['minimum_jacobian'],0.);self.assertLess(r['metrics']['energy_balance_error_w'],1e-8)
        self.assertAlmostEqual(b['metrics']['volume_m3'],p['width_m']*p['depth_m']*.003,places=12)
        with self.assertRaises(ValidationError):hexa(p,{'analytic_reference':1})
    def test_exports(self):
        p=copy.deepcopy(DEFAULT);p['mesh']=[2,2,2];p['analytic_reference']=False;p['temperature_k']={'x_min':300.,'x_max':310.}
        d={'analytic_reference':True,'refinement_steps':2}
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/'adaptive';execute(dict(geometry={'kind':'embedded'},project=p,analysis='adaptive_thermal',controls=d),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
            p['temperature_k']={'z_min':300.,'z_max':310.};dest=Path(tmp)/'brick';execute(dict(geometry={'kind':'embedded'},project=p,analysis='hexa_thermal',controls={'analytic_reference':True}),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
            p['temperature_k']={};dest=Path(tmp)/'tensor';d=dict(conductivity_tensors_w_mk={'Conductive solid':[[5,1,0],[1,3,.2],[0,.2,2]]},affine_boundary=dict(origin_k=300.,gradient_k_m=[170.,-80.,120.]),analytic_reference=True)
            execute(dict(geometry={'kind':'embedded'},project=p,analysis='anisotropic_thermal',controls=d),dest)
            for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
