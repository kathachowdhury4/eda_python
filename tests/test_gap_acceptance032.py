import unittest,copy,math,json,tempfile,time,resource,platform
from pathlib import Path
from eda.spec import ValidationError
from eda.workflow031 import run,verify,batch,admission,surrogate
from eda.digital_project029 import elaborate,timing,equivalence,timed_simulation
from eda.fpga_dft030 import map_luts,scan_insert
from eda.digital import eval_net,order
from eda.reliability030 import fatigue,fracture
from eda.rf_analysis030 import load_pull
from eda.package_layout030 import placement
from eda.physical_signoff030 import place
from eda.simulation_project import DEFAULT
from eda.engineering_project import execute
from eda.advanced_mesh_project import adaptive
from eda.field_models030 import wave
from test_fields030 import W
from test_electrostatic_project023 import PORTS,V
from test_structural_dynamics023 import Dynamics
from test_reliability030 import A,K
from test_rf030 import H
from test_package030 import P
from test_physical030 import P as PP
from test_workflow031 import req
class Acceptance(unittest.TestCase):
 def record(self,cap,n,fn,check):
    start=time.perf_counter();r=fn();check(r);self.last=dict(capability=cap,size=n,grade=100.,seconds=time.perf_counter()-start,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine(),grade_basis='exact logical or stated numerical tolerance');print('SCALE032',json.dumps(self.last),flush=True);return r
 def alias(self,*names):
    for x in names:print('SCALE032',json.dumps(dict(self.last,capability=x,shared_case=self.last['capability'])),flush=True)
 def test_digital_scale(self):
    for n in (64,240):
      gates=[dict(id='y' if i==n-1 else 'g'+str(i),op='NOT',args=['a' if i==0 else 'g'+str(i-1)]) for i in range(n)]
      h=dict(top='top',modules=dict(top=dict(inputs=['a'],outputs=['y'],gates=gates,instances=[])))
      net=self.record('RTL elaboration',n,lambda:elaborate(h),lambda x:self.assertEqual(len(x['gates']),n))
      c=dict(main=dict(delays_ns={'NOT':[1.,2.]},period_ns=2*n+1.,setup_ns=.5,hold_ns=.1,uncertainty_ns=.1))
      self.record('Static timing',n,lambda:timing(net,c),lambda x:self.assertEqual(x['main']['y']['late_ns'],2*n))
      r=self.record('Formal equivalence',n,lambda:equivalence(net,dict(inputs=['a'],outputs=['y'],gates=[dict(id='y',op='BUF',args=['a'])])),lambda x:self.assertTrue(x['equivalent']))
      # LUT mapper may collapse the chain; its own exhaustive replay must certify output.
      self.record('Logic synthesis',n,lambda:map_luts(net,3),lambda x:self.assertEqual(x['verified_vectors'],2))
      vs=[dict(tick=i*(n+1),inputs={'a':str(i%2)}) for i in range(40)]
      def check(x):
       out=[(q['tick'],q['changes']['y']) for q in x['trace'] if 'y' in q['changes']];self.assertEqual(out,[(k*(n+1)+n,str(k%2)) for k in range(40)])
      self.record('Gate-level simulation',n*40,lambda:timed_simulation(net,vs,dict(NOT=1)),check)
      with self.assertRaises(ValidationError):timing(net,dict(main=dict(c['main'],delays_ns={'NOT':[2.,1.]})))
      with self.assertRaises(ValidationError):equivalence(net,dict(net,inputs=['b']))
    for n in (100,1000):
      fs=['f'+str(i) for i in range(n)];v=dict(scan_enable=False,functional_d={f:i%2 for i,f in enumerate(fs)},scan_in=[0]*4,reset=False)
      self.record('DFT scan insertion',n,lambda:scan_insert(dict(flops=fs,chains=4,vectors=[v])),lambda x:self.assertEqual(x['trace'][0]['state'],v['functional_d']))
 def test_workflow_scale_and_variants(self):
    with tempfile.TemporaryDirectory() as t:
      p=Path(t)
      for n in (10,64):
       specs=[dict(id='job'+str(j),request=req(1000.+j*10)) for j in range(n)]
       def check(rows):
        self.assertEqual(len(rows),n);self.assertTrue(all(x['status']=='succeeded' for x in rows))
        for j in range(n):
         d=p/('b'+str(n))/('job'+str(j));self.assertTrue(verify(d)['verified']);x=json.loads((d/'results.json').read_text());self.assertAlmostEqual(x['vapor_mass_fraction'][-1],(1000.+j*10)/20000.)
       self.record('Simulation batch scheduler',n,lambda:batch(specs,p/('b'+str(n)),workers=4),check);self.alias('Artifact provenance','Unified engineering project')
      for n in (8,64):
       def admit_all():
        out=[]
        for j in range(n):
         q=1000.+j*10;spec=dict(model_id='pack'+str(n)+'_'+str(j),version=1,request=req(q),reference=q/20000.,tolerance=.01,metric_path=['vapor_mass_fraction',-1]);out.append(admission(spec,p/'lib'))
        return out
       self.record('Model library admission',n,admit_all,lambda rows:self.assertTrue(all(abs(x['grade']-100)<1e-8 for x in rows)))
      for deg in (1,3,5):
       f=lambda x:1+x**deg;tx=[float(x) for x in range(8)];vx=[.5,2.5,5.5];r=surrogate(dict(train_x=tx,train_y=list(map(f,tx)),validation_x=vx,validation_y=list(map(f,vx)),predict_x=[3.5],degree=deg,tolerance=.01));self.assertAlmostEqual(r['predictions'][0],f(3.5),places=7)
 def test_variants_and_failures(self):
    with self.assertRaises(ValidationError):fatigue(dict(A,creep_a=-1.))
    with self.assertRaises(ValidationError):load_pull(dict(source=H,loads_ohm=[0.]))
    r=fracture(K);self.assertAlmostEqual(r['energy_release_j_m2'],r['stress_intensity_pa_sqrt_m']**2*(1-K['poisson']**2)/K['young_pa'])
    a=placement(P);b=placement(dict(P,outline=[12,8],clearance_sites=0));self.assertEqual(a['die_area_sites2'],b['die_area_sites2']);self.assertNotEqual(a['utilization'],b['utilization'])
    a=place(PP);b=place(dict(PP,edges=[['L','A',3.],['R','A',1.],['L','B',1.],['R','B',3.]]));self.assertNotEqual(a['targets'],b['targets']);self.assertEqual(a['occupied_sites'],b['occupied_sites'])
    r=wave(W);self.assertLess(r['residual_energy_ratio'],.001)
 def test_electrostatic_and_dynamic_project_exports(self):
    import scipy.constants as sc
    with tempfile.TemporaryDirectory() as t:
      for n in (3,8):
       p=copy.deepcopy(DEFAULT);p['mesh']=[n,n,n];p['layers'].append(dict(p['layers'][0],name='dielectric2',thickness_m=.001))
       q=dict(geometry={'kind':'embedded'},project=p,analysis='electrostatic',controls=dict(permittivity={'Conductive solid':3.,'dielectric2':6.},ports=PORTS,voltages=V));d=Path(t)/('cap'+str(n));r=execute(q,d);self.assertTrue(verify(d)['verified']);self.assertAlmostEqual(r['maxwell_capacitance_f'][0][0]/(sc.epsilon_0*.004*.004/(.002/3+.001/6)),1.,places=9)
      p,d=Dynamics().fixture();d['load_scale']=[0.]*11;q=dict(geometry={'kind':'embedded'},project=p,analysis='dynamics',controls=d);out=Path(t)/'dyn';r=execute(q,out);self.assertTrue(verify(out)['verified']);self.assertLess(max(abs(x['energy_j']/r['history'][0]['energy_j']-1) for x in r['history']),1e-9)
