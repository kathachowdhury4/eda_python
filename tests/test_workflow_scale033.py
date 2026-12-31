import unittest,math,time,json,platform,resource,tempfile,copy
from pathlib import Path
import numpy as np
from scipy.constants import epsilon_0
from fastapi.testclient import TestClient
from eda.package_layout030 import route
from eda.integration031 import fanout,die_link
from eda.physical_signoff030 import place
from eda.project_clients031 import edit,desktop_submit
from eda.web import create_app
from test_package030 import R
from test_integration031 import L
from test_engineering_project023 import fixture_spec
class WorkflowScale033(unittest.TestCase):
 def rec(self,c,n,fn,grade):
    t=time.perf_counter();r=fn();g=float(grade(r));self.assertGreaterEqual(g,95.,c);self.last=dict(capability=c,size=n,grade=g,seconds=time.perf_counter()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine());print('SCALE033',json.dumps(self.last),flush=True);return r
 def alias(self,c):print('SCALE033',json.dumps(dict(self.last,capability=c,shared_case=self.last['capability'])),flush=True)
 def test_organic_and_fanout(self):
    for n,segments,pitch in ((10,20,1e-4),(40,40,5e-5)):
      r=dict(R,shape=[segments+2,2*n+1,1],blocked=[],pitch_m=pitch,relative_permittivity=3.5,nets=[dict(name=f'n{j}',pins=[[0,2*j,0],[segments,2*j,0]]) for j in range(n)])
      def check(o):
       self.assertEqual(len(o['extracted_connectivity']),n);length=segments*pitch;rr=r['rho_ohm_m']*length/(r['trace_thickness_m']*r['trace_width_m']);cc=epsilon_0*3.5*r['trace_width_m']*length/r['dielectric_height_m'];err=[]
       for x in o['nets']:
        self.assertEqual(x['planar_segments'],segments);self.assertEqual(x['vias'],0);err.extend([abs(x['total_conductor_resistance_ohm']/rr-1),abs(x['parallel_plate_capacitance_f']/cc-1)])
       return 100*(1-max(err))
      self.rec('Organic substrate',n*segments,lambda:route(r),check)
      r2=dict(r,shape=[segments+3,2*n+1,1]);del r2['nets']
      s=dict(die=[0,0,3,2*n],signals=[dict(name=f'n{j}',pad=[1,2*j,0],ball=[segments+1,2*j,0]) for j in range(n)],routing=r2)
      self.rec('Fan-out wafer package',n*segments,lambda:fanout(s),lambda o:check(o['routing']))
 def test_link_and_placement(self):
    for n in (101,1001):
      s=dict(L,lengths_m=[.01,.02],attenuation_np_m=0.,frequency_hz=np.linspace(0,2e9,n).tolist())
      def check(r):
       exact=abs(np.cos(np.pi*np.asarray(s['frequency_hz'])*.01/2e8));self.assertAlmostEqual(r['skew_s'],.01/2e8);return 100*(1-np.max(abs(np.asarray(r['differential_magnitude'])-exact)))
      self.rec('Die-to-die channel',n,lambda:die_link(s),check)
    for n in (16,60):
      s=dict(anchors={f'a{i}':[float(2*i),0.] for i in range(n)},widths={f'c{i}':1 for i in range(n)},edges=[[f'a{i}',f'c{i}',1.] for i in range(n)],rows=2,sites=2*n)
      def check(r):
       self.assertEqual(r['occupied_sites'],n);self.assertLess(r['total_displacement_sites'],1e-9);self.assertEqual({k:tuple(v) for k,v in r['positions'].items()},{f'c{i}':(2*i,0) for i in range(n)});return 100.
      self.rec('Global placement',n,lambda:place(s),check)
 def test_editor_viewer_clients(self):
    with tempfile.TemporaryDirectory() as t:
      app=create_app(str(Path(t)/'db.sqlite'));c=TestClient(app);headers={'X-EDA-Token':app.state.local_token}
      for n in (48,96):
       s=dict(kind='engineering',project=fixture_spec());changes=dict(radius_m=.003,angular=n,radial=3);edited,geo=edit(s,changes)
       def run():
        a=desktop_submit(edited,Path(t)/str(n));resp=c.post('/api/project-workflow',headers=headers,json={'request':s,'changes':changes,'include_view':True});self.assertEqual(resp.status_code,200,resp.text[:1000]);b=resp.json();return a,b
       def check(r):
        a,b=r;self.assertEqual(a['result'],b['result']);self.assertIn('computed_project_result',b['viewer_html']);self.assertGreater(len(b['viewer_html']),1000);self.assertAlmostEqual(b['geometry_verification']['volume_grade'],geo['volume_grade']);self.assertEqual(s['project']['geometry']['radius_m'],.002)
        expected=epsilon_0*4*math.pi*(.003**2-.0005**2)/.004;return min(geo['volume_grade'],100*(1-abs(b['result']['energy_j']/(expected*.5)-1)))
       self.rec('Interactive 3D editor',n*3*4,run,check);self.alias('Results visualization');self.alias('API and desktop interoperability')
