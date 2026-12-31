import unittest,tempfile,threading,json,math
from pathlib import Path
from eda.workflow031 import run,verify,batch,admission,optimize,surrogate,export_analysis
from eda.spec import ValidationError
from test_cooling031 import B
def req(q):return dict(kind='cooling',project=dict(analysis='boiling',controls=dict(B,heat_per_length_w_m=q)))
class Workflow(unittest.TestCase):
 def test_atomic_provenance_and_batch(self):
    with tempfile.TemporaryDirectory() as t:
      p=Path(t);r=run(req(5000.),p/'run');self.assertAlmostEqual(r['result']['vapor_mass_fraction'][-1],.25);self.assertTrue(verify(p/'run')['verified'])
      (p/'run'/'results.json').write_text('{}')
      with self.assertRaises(ValidationError):verify(p/'run')
      with self.assertRaises(ValidationError):run(req(50000.),p/'bad')
      self.assertFalse((p/'bad').exists())
      jobs=[dict(id=str(i),request=req(q)) for i,q in enumerate((5000.,10000.,50000.))]
      rows=batch(jobs,p/'batch',workers=2);self.assertEqual([r['status'] for r in rows],['succeeded','succeeded','failed'])
      ev=threading.Event();ev.set();self.assertTrue(all(r['status']=='cancelled' for r in batch(jobs,p/'cancel',cancel=ev)))
      with self.assertRaises(ValidationError):batch([jobs[0],dict(jobs[0],id='other')],p/'dup')
 def test_reference_admission(self):
    with tempfile.TemporaryDirectory() as t:
      spec=dict(model_id='boiling',version=1,request=req(5000.),reference=.25,tolerance=.01,metric_path=['vapor_mass_fraction',-1]);r=admission(spec,t);self.assertEqual(r['grade'],100.)
      with self.assertRaises(ValidationError):admission(spec,t)
      with self.assertRaises(ValidationError):admission(dict(spec,version=2,reference=.5),t)
      self.assertFalse((Path(t)/'boiling-v2').exists())
 def test_optimizer_and_surrogate(self):
    for n in (11,101,1001):
      R=[1+i*4/(n-1) for i in range(n)];s=dict(voltage_v=2.,target_current_a=1.,max_power_w=2.5,resistances_ohm=R);r=optimize(s);ex=min((x for x in R if 4/x<=2.5),key=lambda x:(abs(2/x-1),4/x,x));self.assertEqual(r['best']['resistance_ohm'],ex)
    with self.assertRaises(ValidationError):optimize(dict(s,max_power_w=.1))
    x=[0.,1.,2.,3.,4.];y=[2+3*v+v*v for v in x];v=[.5,1.5,2.5];q=dict(train_x=x,train_y=y,validation_x=v,validation_y=[2+3*t+t*t for t in v],predict_x=[3.5],degree=2,tolerance=.01)
    r=surrogate(q);self.assertAlmostEqual(r['predictions'][0],2+3*3.5+3.5**2);self.assertGreater(r['grade'],99.999)
    with self.assertRaises(ValidationError):surrogate(dict(q,predict_x=[5.]))
    with self.assertRaises(ValidationError):surrogate(dict(q,validation_y=[100.,100.,100.]))
    with tempfile.TemporaryDirectory() as t:
      for kind,spec in [('optimization',s),('surrogate',q)]:d=Path(t)/kind;export_analysis(kind,spec,d);self.assertTrue(verify(d)['verified'])
