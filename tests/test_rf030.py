import unittest,math,tempfile,json,hashlib
from pathlib import Path
from eda.rf_analysis030 import hb,load_pull,monte,rc_eye,execute
from eda.spec import ValidationError
H=dict(source_fourier_a=[0.,1.,0.,0.,0.,0.,0.],frequency_hz=100.,conductance_s=.5,capacitance_f=.001,cubic_a_v3=0.,harmonics=3,samples=101)
M=dict(mean_r_ohm=[1000.,2000.],sigma_r_ohm=[10.,20.],correlation=.6,current_a=.001,samples=100000,seed=30)
E=dict(bits=[0,1,0,1,0,1],bit_period_s=.001,samples_per_bit=20,resistance_ohm=1000.,capacitance_f=1e-7,supply_v=1.)
class RF(unittest.TestCase):
 def test_hb_linear_and_manufactured_nonlinear(self):
    r=hb(H);a=r['voltage_fourier_v'];omega=2*math.pi*H['frequency_hz'];z=1/complex(.5,omega*.001);self.assertAlmostEqual(a[1],z.real);self.assertAlmostEqual(a[2],-z.imag)
    # v=A*cos(t), i=g*v+b*v^3+C*dv/dt; cubic cos coefficients exact.
    A=.7;b=.8;src=[0.,.5*A+3*b*A**3/4,-.001*omega*A,0.,0.,b*A**3/4,0.]
    for n in (101,201):
      r=hb(dict(H,source_fourier_a=src,cubic_a_v3=b,samples=n));self.assertAlmostEqual(r['voltage_fourier_v'][1],A,places=10);self.assertLess(r['rms_unprojected_residual_a'],1e-9);self.assertAlmostEqual(r['source_power_w'],.5*A*A/2+b*3*A**4/8,places=10)
    with self.assertRaises(ValidationError):hb(dict(H,cubic_a_v3=-1.))
 def test_load_pull_and_variation(self):
    r=load_pull(dict(source=dict(H,capacitance_f=0.),loads_ohm=[.5,1.,2.,4.]));self.assertEqual(r['best']['load_ohm'],2.)
    for row in r['rows']:self.assertAlmostEqual(row['load_power_w'],(.5+1/row['load_ohm'])**(-2)/2/row['load_ohm'])
    for rho in (-.6,.6):
      m=dict(M,correlation=rho);a=monte(m);self.assertEqual(a,monte(m));self.assertLess(abs(a['std_v']/a['analytic_std_v']-1),.02);self.assertLess(abs(a['sample_correlation']-rho),.02)
    with self.assertRaises(ValidationError):monte(dict(M,correlation=1.))
 def test_eye_reference_and_exports(self):
    r=rc_eye(E);self.assertAlmostEqual(r['center_samples_v'][1],1-math.exp(-5));self.assertGreater(r['center_eye_opening_v'],.98)
    self.assertLess(rc_eye(dict(E,capacitance_f=1e-6))['center_eye_opening_v'],r['center_eye_opening_v'])
    with self.assertRaises(ValidationError):rc_eye(dict(E,samples_per_bit=3))
    with tempfile.TemporaryDirectory() as t:
      for a,s in [('hb',H),('load_pull',dict(source=H,loads_ohm=[1.,2.])),('monte',M),('rc_eye',E)]:
       d=Path(t)/a;execute(dict(analysis=a,controls=s),d)
       for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
