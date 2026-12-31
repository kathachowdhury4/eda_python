import unittest,math,tempfile
from pathlib import Path
from eda.brd_optical031 import ray,coupler,rf_sweep
from eda.workflow031 import verify
class Optics(unittest.TestCase):
 def test_fresnel_snell(self):
    r=ray(dict(n1=1.,n2=1.5,angle_rad=0.));self.assertAlmostEqual(r['reflectance_s'],.04);self.assertAlmostEqual(r['reflectance_p'],.04)
    t=.4;r=ray(dict(n1=1.,n2=1.5,angle_rad=t));self.assertAlmostEqual(1.5*math.sin(r['transmitted_rad']),math.sin(t));self.assertAlmostEqual(r['reflectance_s']+r['transmittance_s'],1.)
    self.assertTrue(ray(dict(n1=1.5,n2=1.,angle_rad=1.))['total_internal_reflection'])
 def test_coupler_reference(self):
    s=dict(length_m=1.,coupling_per_m=math.pi/4,loss_np_m=.2,input_w=2.,wavelength_m=1e-6,temperature_k=310.,reference_temperature_k=300.,n_reference=1.5,dn_dT=1e-4)
    r=coupler(s);self.assertAlmostEqual(r['through_w'],math.exp(-.2));self.assertAlmostEqual(r['cross_w'],math.exp(-.2));self.assertAlmostEqual(sum(r[k] for k in ('through_w','cross_w','absorbed_w')),2.);self.assertAlmostEqual(r['effective_index'],1.501)
 def test_touchstone_sweep(self):
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';s=dict(frequencies_hz=[1e6,1e9],resistance_ohm=50.,inductance_h=0.,reference_ohm=50.);r=rf_sweep(s,d);self.assertTrue(verify(d)['verified'])
      for x,line in zip(r,(d/'series.s2p').read_text().splitlines()[1:]):
        f,a,b,c,e,*_=map(float,line.split());self.assertEqual(f,x['frequency_hz']);self.assertAlmostEqual(a,1/3);self.assertAlmostEqual(c,2/3);self.assertAlmostEqual(x['power_deficit'],4/9)
