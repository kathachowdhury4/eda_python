import math,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.spice_project029 import parse,run,execute
from eda.spec import ValidationError
from eda.circuit_advanced import newton,DEFAULT
RC='V1 in 0 1\nR1 in out 1k\nC1 out 0 1u\n.end'
def spec(net,mode,**controls):return dict(netlist=net,analysis=mode,probe='out',controls=controls)
class Spice(unittest.TestCase):
 def test_dc_ac_and_inductor(self):
    for r in (1000,2000):
      net=f'V1 in 0 5\nR1 in out {r}\nR2 out 0 3k\n.end';res=run(spec(net,'dc'));self.assertAlmostEqual(res['probe_v'],5*3000/(r+3000));self.assertLess(res['residual'],1e-10)
    for x in run(spec(RC,'ac',frequencies_hz=[10,100,1000]))['rows']:
      H=1/(1+2j*math.pi*x['frequency_hz']*.001);self.assertAlmostEqual(complex(x['real_v'],x['imag_v']),H,places=11)
    net='V1 in 0 1\nL1 in out 1m\nR1 out 0 10\n.end';self.assertAlmostEqual(run(spec(net,'dc'))['probe_v'],1.)
 def test_transient_refine_and_rl(self):
    for net,tau,reverse in [(RC,.001,False),('V1 in 0 1\nL1 in out 1m\nR1 out 0 10\n.end',.0001,False)]:
      errors=[]
      for n in (20,80):
       x=run(spec(net,'transient',dt_s=tau/n,source_scale=[1.]*n))['rows'][-1];self.assertLess(x['residual'],1e-8);errors.append(abs(x['probe_v']-(1-math.exp(-1))))
      self.assertLess(errors[-1],errors[0]);self.assertLess(errors[-1]/(1-math.exp(-1)),.05)
 def test_noise_and_export(self):
    for x in run(spec(RC,'noise',frequencies_hz=[10,100,1000],temperature_k=300.))['rows']:
      ex=4*1.380649e-23*300*1000/(1+(2*math.pi*x['frequency_hz']*.001)**2);self.assertAlmostEqual(x['voltage_psd_v2_hz']/ex,1.,places=11)
    with tempfile.TemporaryDirectory() as t:
     for analysis,controls in [('noise',dict(frequencies_hz=[100],temperature_k=300.)),('dc',{}),('ac',dict(frequencies_hz=[100])),('transient',dict(dt_s=.00005,source_scale=[1.]*20))]:
      dest=Path(t)/analysis;execute(spec(RC,analysis,**controls),dest)
      for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
 def test_bad_and_nonlinear_reference(self):
    for n in ('R1 a 0 -1\n.end','R1 a 0 1k\nR1 b 0 2k\n.end','R1 a 0 1k','R1 a 0 1q\n.end'):
      with self.assertRaises(ValidationError):parse(n)
    with self.assertRaises(ValidationError):run(spec('R1 a b 100\nR2 out 0 100\n.end','dc'))
    r=newton(**DEFAULT);self.assertAlmostEqual(r['metrics']['probe_v'],.025*math.log(2),places=9);self.assertLess(r['metrics']['residual'],1e-10)
