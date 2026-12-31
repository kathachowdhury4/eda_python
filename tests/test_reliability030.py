import unittest,math,tempfile,json,hashlib
from pathlib import Path
from eda.reliability030 import friction,fatigue,fracture,thermal_feedback,execute
from eda.spec import ValidationError
F=dict(normal_force_n=10.,mu=.2,tangent_stiffness_n_m=100.,displacements_m=[0.,.01,.04,.02,-.02])
A=dict(blocks=[dict(stress_amplitude_pa=100e6,cycles=100.,creep_stress_pa=1e6,hold_s=10.)],sn_reference_pa=100e6,sn_reference_cycles=1000.,sn_exponent=3.,creep_a=1e-20,creep_n=2.)
K=dict(stress_pa=100e6,crack_half_length_m=.001,geometry_factor=1.,young_pa=200e9,poisson=.3,plane_strain=True,toughness_pa_sqrt_m=1e7)
T=dict(ambient_k=300.,r0_ohm=2.,alpha_per_k=.004,thermal_resistance_k_w=10.,current_a=1.)
class Rel(unittest.TestCase):
 def test_friction_hysteresis(self):
    r=friction(F);self.assertEqual([round(x['reaction_n'],9) for x in r['history']],[0.,1.,2.,0.,-2.]);self.assertAlmostEqual(r['dissipation_j'],.08);self.assertLess(r['energy_balance_j'],1e-12)
    self.assertAlmostEqual(friction(dict(F,displacements_m=[0,.02,.04,.03,.02,0,-.02]))['dissipation_j'],r['dissipation_j'])
    with self.assertRaises(ValidationError):friction(dict(F,mu=-1))
 def test_damage_and_lefm_scaling(self):
    r=fatigue(A);self.assertAlmostEqual(r['miner_damage'],.1);self.assertAlmostEqual(r['creep_strain'],1e-7)
    b=dict(A['blocks'][0],stress_amplitude_pa=200e6);self.assertAlmostEqual(fatigue(dict(A,blocks=[b,b]))['miner_damage'],1.6)
    r=fracture(K);r2=fracture(dict(K,crack_half_length_m=.004));self.assertAlmostEqual(r2['stress_intensity_pa_sqrt_m']/r['stress_intensity_pa_sqrt_m'],2.);self.assertAlmostEqual(r2['energy_release_j_m2']/r['energy_release_j_m2'],4.)
    self.assertAlmostEqual(r['energy_release_j_m2'],math.pi*.001*(100e6)**2*(1-.3**2)/200e9)
    with self.assertRaises(ValidationError):fracture(dict(K,crack_half_length_m=0.))
 def test_feedback_and_exports(self):
    for I in (0.,1.,2.):
      r=thermal_feedback(dict(T,current_a=I));q=2*I**2*10;self.assertAlmostEqual(r['temperature_k'],300+q/(1-.004*q),places=7);self.assertLess(r['thermal_balance_w'],1e-7)
    with self.assertRaises(ValidationError):thermal_feedback(dict(T,current_a=5.))
    with tempfile.TemporaryDirectory() as t:
      for a,s in [('friction',F),('fatigue',A),('fracture',K),('thermal_feedback',T)]:
       d=Path(t)/a;execute(dict(analysis=a,controls=s),d)
       for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
