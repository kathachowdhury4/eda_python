import unittest,time,json,platform,resource,math
import numpy as np
import test_nonlinear_structural022 as nl
import test_coupled_nonlinear023 as cp
import test_modal025 as mo
import test_structural_dynamics023 as dy
import test_frictionless_contact025 as fc
import test_elastoplastic025 as ep
from test_reliability030 import K
from eda.simulation_project import prepare_project
from eda.sweep033 import fracture_sweep
from eda.spec import ValidationError
class Structural033(unittest.TestCase):
 def rec(self,c,n,fn,grade):
    t=time.perf_counter();r=fn();g=float(grade(r));self.assertGreaterEqual(g,95.,c);print('SCALE033',json.dumps(dict(capability=c,size=n,grade=g,seconds=time.perf_counter()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine())),flush=True);return r
 def test_nonlinear(self):
    for n in (5,8):
      p,d=nl.fixture();p['mesh']=[n]*3
      self.rec('Finite-strain hyperelasticity',6*n**3,lambda:nl.solve_nonlinear(p,d),lambda r:min(v['grade'] for v in r['analytic_references'].values()))
 def test_thermoelastic(self):
    for n,steps,alpha in ((3,20,1e-4),(5,40,2e-4)):
      p,d,m=cp.fixture();p['mesh']=[n]*3;p['layers'][0]['alpha_per_k']=alpha;d['duration_step_s']=1/steps;d['voltage_scale']=[1.]*steps
      def check(r):
       te=r['electrothermal'];me=r['nonlinear_mechanical'];a=1+alpha*(te['metrics']['max_temperature_k']-300.);mu=1e8/2.5;lam=1e8*.25/(1.25*.5);expected=mu/a**2-3*lam*math.log(a)-mu
       self.assertLess(me['metrics']['max_displacement_m'],1e-12);return min(te['analytic_references']['temperature_rise']['grade'],100*(1-np.max(abs(np.asarray(me['cell_cauchy_stress_pa'])-expected*np.eye(3)))/abs(expected)))
      self.rec('Thermoelastic coupling',6*n**3*steps,lambda:cp.solve(p,d,m),check)
 def test_modal_and_dynamics(self):
    for mesh in ([4,4,10],[5,5,12]):
      p,d=mo.fixture();p['mesh']=mesh
      self.rec('Modal analysis',6*math.prod(mesh),lambda:mo.solve(p,d),lambda r:r['analytic_references']['grade'])
    for mesh,steps in (([4,4,10],10),([6,6,12],20)):
      p,d=dy.Dynamics().fixture();p['mesh']=mesh;v=prepare_project(p)['v'];u=np.zeros_like(v);u[:,2]=1e-6*np.sin(np.pi*v[:,2]/.004)
      d.update(initial_displacement_m=u.tolist(),initial_velocity_m_s=np.zeros_like(v).tolist(),load_scale=[0.]*(steps+1),dt_s=1e-5/steps)
      def check(r):
       e=r['history'][0]['energy_j'];self.assertLess(max(abs(x['energy_j']/e-1) for x in r['history']),1e-8);expected=1e-6*np.cos(np.pi/.004*math.sqrt(1e7/1000)*1e-5);return 100*(1-abs(r['metrics']['peak_displacement_m']/expected-1))
      self.rec('Transient structural dynamics',6*math.prod(mesh)*steps,lambda:dy.solve(p,d),check)
 def test_contact_and_plastic(self):
    for n in (5,9):
      p,d=fc.fixture();p['mesh']=[n]*3
      self.rec('Frictionless contact',6*n**3,lambda:fc.solve(p,d),lambda r:r['analytic_references']['force_grade'])
    for n in (4,7):
      p,d=ep.fixture();p['mesh']=[n]*3
      self.rec('Elastoplasticity',6*n**3*len(d['load_factors']),lambda:ep.solve(p,d),lambda r:min(x['reference_grade'] for x in r['history']))
 def test_fracture_sweep(self):
    for n in (1000,100000):
      a=np.linspace(.0001,.02,n);ref=math.pi*a*K['stress_pa']**2*(1-K['poisson']**2)/K['young_pa']
      def check(r):
       actual=np.array([x['energy_release_j_m2'] for x in r]);self.assertEqual(len(r),n);self.assertTrue(np.all(np.diff(actual)>0));self.assertEqual([x['critical_threshold_exceeded'] for x in r],list(K['stress_pa']*np.sqrt(math.pi*a)>=K['toughness_pa_sqrt_m']));return 100*(1-np.max(abs(actual/ref-1)))
      self.rec('Fracture mechanics',n,lambda:fracture_sweep(K,a.tolist()),check)
    with self.assertRaises(ValidationError):fracture_sweep(K,[0.])
