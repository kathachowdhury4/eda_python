import unittest,math,tempfile
from pathlib import Path
from eda.brd_device032 import implant,process_layers,transport,electrothermal,extract,optical_stack,execute
from eda.workflow031 import verify
from eda.spec import ValidationError
I=dict(dose_m2=1e16,range_m=1e-7,straggle_m=1e-8,diffusion_m2_s=1e-18,time_s=100.,points=1001)
P=dict(layers=[dict(material='Si',thickness_m=1e-6)],operations=[dict(kind='deposit',material='oxide',thickness_m=2e-8),dict(kind='etch',material='oxide',thickness_m=1e-8)])
T=dict(n_m3=1e16,p_m3=1e16,ni_m3=1e16,n1_m3=1e16,p1_m3=1e16,tau_n_s=1e-6,tau_p_s=1e-6,mu0_m2_vs=.1,field_v_m=1e6,saturation_m_s=1e5,well_m=1e-9,mass_ratio=1.)
E=dict(ambient_k=300.,r0_ohm=10.,alpha_per_k=.01,thermal_resistance_k_w=2.,currents_a=[0.,.5,1.])
O=dict(wavelengths_m=[5e-7],incident_n=1.,substrate_n=2.25,layers=[dict(thickness_m=5e-7/6,a_x=1.5,b_x_m2=0.,a_y=1.6,b_y_m2=0.)],polarization='x')
class Device(unittest.TestCase):
 def test_process_and_diffusion(self):
    for n in (101,1001,10001):
      r=implant(dict(I,points=n));self.assertAlmostEqual(r['dose_integral_m2']/I['dose_m2'],1.,places=10);self.assertAlmostEqual(r['sigma_m'],math.sqrt(3)*1e-8)
    r=process_layers(P);self.assertAlmostEqual(r['total_m'],1.01e-6);self.assertEqual(r['interfaces'][-1]['material'],'oxide')
    with self.assertRaises(ValidationError):process_layers(dict(P,operations=[dict(kind='etch',material='Si',thickness_m=2e-6)]))
 def test_transport_and_device_calibration(self):
    r=transport(T);self.assertEqual(r['srh_m3_s'],0.);self.assertAlmostEqual(r['drift_velocity_m_s'],50000.);self.assertAlmostEqual(r['confinement_ev'],.376030162,places=6)
    r=electrothermal(E);self.assertAlmostEqual(r['rows'][-1]['temperature_k'],325.);self.assertLess(r['rows'][-1]['thermal_residual_w'],1e-10)
    with self.assertRaises(ValidationError):electrothermal(dict(E,currents_a=[0.,3.]))
    r=extract(dict(voltage_v=[0.,2.,4.,6.],current_a=[0.,1.,2.,3.]));self.assertEqual(r['resistance_ohm'],2.);self.assertEqual(r['rms_v'],0.)
 def test_optical_frequency_and_artifacts(self):
    r=optical_stack(O)['rows'][0];self.assertLess(r['reflectance'],1e-12);self.assertAlmostEqual(r['transmittance'],1.);self.assertGreater(optical_stack(dict(O,polarization='y'))['rows'][0]['reflectance'],0.)
    r=optical_stack(dict(O,layers=[]))['rows'][0];self.assertAlmostEqual(r['reflectance'],((1-2.25)/(1+2.25))**2)
    with tempfile.TemporaryDirectory() as t:
      for a,s in [('implant',I),('process',P),('transport',T),('electrothermal',E),('optical',O)]:
       d=Path(t)/a;execute(dict(analysis=a,controls=s),d);self.assertTrue(verify(d)['verified'])
