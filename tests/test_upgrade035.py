import json, math
from pathlib import Path
import unittest,tempfile
from eda.upgrade035.registry import UPGRADES,catalog,compare,METHODS
from eda.workflow031 import run,verify
from eda.errors import ValidationError

STRESS={
'D01-F01':dict(n=4),
'D01-F02':dict(initial=[1e16,2e16,3e16],face_flux=[0.,0.,0.],dt=.001,steps=2),
'D01-F03':dict(velocity=1e-12,left=1e16,right=1e16),
'D01-F11':dict(n=1e16,p=math.nextafter(1e16,math.inf),ni=1e16),
'D01-F12':dict(n=1e16,p=math.nextafter(1e16,math.inf),ni=1e16),
'D01-F13':dict(n=1e16,p=math.nextafter(1e16,math.inf),ni=1e16),
'D02-F11':dict(rate=1e-15,time=1.),
'D04-F06':dict(dt=.005,steps=3),
'D04-F07':dict(dt=.005,steps=3),
'D04-F08':dict(dt=.005,steps=3),
'D04-F09':dict(duration=.01,tol=1e-4,dt_initial=.002),
'D04-F12':dict(duration=1e-19),
'D04-F13':dict(period=1e-19,duty=.3),
'D04-F17':dict(capacitance=1e-6,f_low=1e15,f_high=1.01e15),
'D14-F02':dict(cells=64,courant=.7,steps=20,mode=12),
'D15-F01':dict(nx=2,ny=2,nz_per_layer=1,cold=300.,hot=300.,heat=1e8),
'D15-F07':dict(surface=math.nextafter(300.,math.inf),ambient=300.),
'D15-F19':dict(alpha=.0495,max_iter=10),
'D03-F03':dict(vbc=.025851999786435*math.log1p(.495*math.expm1(1.)),vbe=.025851999786435),
'D03-F17':dict(vg=1.,vs=0.,vd=1e-17),
'D09-F09':dict(points=[[1e15,1e15],[1e15+1,1e15+2]],gamma=.1),
'D12-F15':dict(load=1.,time=1e-7),
'D17-F15':dict(area=1e-4,density=10000.,alpha=1e20),
'D19-F19':dict(mean=20.,incumbent=0.,sigma=1.),

}

class UpgradeTests(unittest.TestCase):
 def test_default_candidates(self):
    for fid in UPGRADES:
      with self.subTest(fid=fid):
        r=compare(fid,run_or=False);u=r['comparison'][1]
        self.assertTrue(u['eligible'],u)
        self.assertGreaterEqual(u['grade'],99.9)
        self.assertTrue(all(u['checks'].values()))

 def test_stress_candidates(self):
    for fid,params in STRESS.items():
      with self.subTest(fid=fid):
        r=compare(fid,params,run_or=False);u=r['comparison'][1]
        self.assertTrue(u['eligible'],u)
        self.assertGreaterEqual(u['grade'],99.9)
        self.assertTrue(all(u['checks'].values()))
        self.assertTrue(r['material_improvement'],r['comparison'])

 def test_or_and_workflow(self):
     tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup);tmp_path=Path(tmp.name)
     r=compare('D04-F07')
     assert r['or_selection'] and len(r['or_selection']['method_picks'])==14
     assert set(r['or_selection']['method_picks'])==set(METHODS)
     assert r['selected']=='upgrade'
     d=tmp_path/'model';r=run({'kind':'model_upgrade','project':{'family_id':'D04-F12','parameters':STRESS['D04-F12']}},d)
     assert verify(d)['verified'] and r['result']['selected']=='upgrade'
     assert json.loads((d/'model_selection.json').read_text())['family_id']=='D04-F12'

 def test_catalog_and_no_alias(self):
     c=catalog();assert len(c)==400 and len({r['family_id'] for r in c})==400
     assert sum(r['upgrade_id'] is not None for r in c)==len(UPGRADES)
     assert sum(not r['core_available'] for r in c)==18
     assert all('Maxwell' in str(x) or 'maxwell' in str(x).lower() for x in catalog('Maxwell'))
     blocked=next(x['family_id'] for x in c if not x['core_available'])
     with self.assertRaises(ValidationError):compare(blocked)

 def test_core_default(self):
     assert compare('D04-F12')['selected']=='core'
     fid=next(r['family_id'] for r in catalog() if r['core_available'] and not r['upgrade_id'])
     assert compare(fid)['status']=='no_upgrade_implemented'

 def test_gate_invalid_input(self):
     with self.assertRaises(ValidationError):compare('D04-F12',{'extra':1})
     r=compare('D15-F19',{'alpha':1.},run_or=False);assert r['selected'] is None

 def test_math_rules(self):
    from eda.upgrade035.maths import probes
    r=probes();self.assertEqual(len(r),7);self.assertTrue(all(r.values()),r)

 def test_3d_volumetric_poisson(self):
    import numpy as np
    from eda.upgrade035.poisson3d import solve
    # Independent continuum manufactured solution varying in all three axes.
    errors=[]
    for n in (8,16,32):
      x=(np.arange(n)+.5)/n;y=x;z=np.arange(1,n+1)/(n+1)
      phi=np.cos(np.pi*x[:,None,None])*np.cos(2*np.pi*y[None,:,None])*np.sin(np.pi*z[None,None,:])
      rho=8.8541878128e-12*2*6*np.pi**2*phi
      r=solve(1.,1.,1.,2.,0.,rho.tolist())
      err=np.linalg.norm(np.asarray(r['field']['nodal_values'])[:,:,1:-1]-phi)/np.linalg.norm(phi)
      errors.append(err)
      self.assertLess(r['metrics']['relative_poisson_residual'],1e-9)
    self.assertLess(errors[1]/errors[0],.32);self.assertLess(errors[2]/errors[1],.32)
    self.assertLess(errors[-1],.005)
