import unittest,math,tempfile,json,hashlib
import numpy as np
from pathlib import Path
from eda.field_models030 import optical,tcad,rlgc,wave,execute,EPS0
from eda.spec import ValidationError
O=dict(core_index=1.5,clad_index=1.45,core_width_m=1e-6,wavelength_m=1.55e-6,clad_extent_m=12e-6,nodes=1001)
T=dict(length_m=1e-6,relative_permittivity=11.7,nodes=101,doping_m3=[1e21]*100,voltage_left_v=0.,voltage_right_v=.1)
R=dict(inner_radius_m=.001,outer_radius_m=.004,conductivity_s_m=5.8e7,relative_permittivity=2.25,relative_permeability=1.,loss_tangent=.001,length_m=.3,frequencies_hz=[1e8,4e8])
W=dict(length_m=1.,speed_m_s=1.,nodes=501,courant=.9,steps=550,boundary='mur',pulse_center_m=.35,pulse_width_m=.05)
class Fields(unittest.TestCase):
 def test_optical_reference(self):
    a=optical(O);b=optical(dict(O,nodes=2001));self.assertGreater(a['grade'],95);self.assertGreater(b['grade'],a['grade']);self.assertAlmostEqual(b['normalization'],1.,places=10)
    with self.assertRaises(ValidationError):optical(dict(O,core_index=1.4))
 def test_tcad_quadratic_and_piecewise(self):
    for n in (51,101,201):
      s=dict(T,nodes=n,doping_m3=[1e21]*(n-1));r=tcad(s);x=np.array(r['x_m']);rho=1.602176634e-19*1e21;exact=.1*x/T['length_m']+rho*x*(T['length_m']-x)/(2*EPS0*T['relative_permittivity'])
      self.assertLess(max(abs(np.array(r['potential_v'])-exact)),1e-10)
    r=tcad(dict(T,doping_m3=[1e21]*50+[-1e21]*50,voltage_right_v=0.));v=r['potential_v'];self.assertLess(max(abs(v[i]+v[-1-i]) for i in range(101)),1e-10)
    with self.assertRaises(ValidationError):tcad(dict(T,doping_m3=[]))
 def test_coax_reference_and_wave_absorption(self):
    r=rlgc(R);a,b=r['rows'];self.assertAlmostEqual(b['resistance_ohm_m']/a['resistance_ohm_m'],2.,places=12);self.assertAlmostEqual(b['conductance_s_m']/a['conductance_s_m'],4.,places=12)
    z=60/math.sqrt(R['relative_permittivity'])*math.log(R['outer_radius_m']/R['inner_radius_m']);self.assertLess(abs(a['impedance_real_ohm']/z-1),.01)
    self.assertLess(b['matched_transfer_magnitude'],a['matched_transfer_magnitude'])
    for n in (501,1001):
      w=dict(W,nodes=n,steps=int(1.0*(n-1)/W['courant']));m=wave(w);d=wave(dict(w,boundary='dirichlet'));self.assertLess(m['residual_energy_ratio'],.001);self.assertGreater(d['residual_energy_ratio'],.8)
    with self.assertRaises(ValidationError):wave(dict(W,courant=1.1))
    with self.assertRaises(ValidationError):rlgc(dict(R,frequencies_hz=[1.]))
 def test_exports(self):
    with tempfile.TemporaryDirectory() as t:
      for a,s in [('optical',O),('tcad',T),('rlgc',R),('wave',W)]:
       d=Path(t)/a;execute(dict(analysis=a,controls=s),d)
       for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
