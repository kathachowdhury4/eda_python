import unittest,tempfile,math,json,hashlib
from scipy.integrate import quad
from pathlib import Path
from eda.cooling_channel031 import channel,boiling,execute
from eda.spec import ValidationError
C=dict(half_gap_m=.01,rho_kg_m3=1000.,nu_m2_s=1e-6,cp_j_kgk=4000.,conductivity_w_mk=.6,pressure_gradient_pa_m=100.,heat_w_m3=1e5,wall_temperature_k=300.,eddy_viscosity_m2_s=1e-5,eddy_profile='constant',turbulent_prandtl=.9,nodes=101)
B=dict(length_m=1.,area_m2=.001,mass_flow_kg_s=.1,inlet_enthalpy_j_kg=100000.,saturated_liquid_enthalpy_j_kg=100000.,latent_heat_j_kg=200000.,rho_liquid_kg_m3=900.,rho_vapor_kg_m3=5.,heat_per_length_w_m=10000.,cells=100)
class Cooling(unittest.TestCase):
 def test_channel_exact_and_refine(self):
    r=channel(C);h=C['half_gap_m'];self.assertAlmostEqual(r['velocity_m_s'][0],100*h*h/(2*1000*(1e-6+1e-5)),places=12);self.assertAlmostEqual(r['temperature_k'][0],300+1e5*h*h/(2*(.6+1000*4000*1e-5/.9)),places=12)
    ref=quad(lambda y:100*y/(1000*(1e-6+1e-5*(1-y/h)**2)),0,h)[0];errors=[]
    for n in (101,401):
      r=channel(dict(C,eddy_profile='wall_damped',nodes=n));errors.append(abs(r['velocity_m_s'][0]-ref));self.assertLess(r['momentum_residual_pa'],1e-12);self.assertLess(r['heat_flux_residual_w_m2'],1e-10)
    self.assertLess(errors[1],errors[0]);self.assertLess(errors[1]/ref,.05)
    with self.assertRaises(ValidationError):channel(dict(C,turbulent_prandtl=0))
 def test_boiling_balance_and_exports(self):
    for q,n in ((5000.,50),(10000.,200)):
      r=boiling(dict(B,heat_per_length_w_m=q,cells=n));x=q/.1/200000
      self.assertAlmostEqual(r['vapor_mass_fraction'][-1],x);self.assertAlmostEqual(r['void_fraction'][-1],(x/5)/((1-x)/900+x/5));self.assertLess(r['energy_residual_w'],1e-8);self.assertLess(r['mass_residual_kg_s'],1e-12)
    with self.assertRaises(ValidationError):boiling(dict(B,heat_per_length_w_m=30000.))
    with tempfile.TemporaryDirectory() as t:
      for a,s in [('channel',C),('boiling',B)]:
       d=Path(t)/a;execute(dict(analysis=a,controls=s),d)
       for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
