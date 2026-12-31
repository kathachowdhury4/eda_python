import unittest,tempfile
from pathlib import Path
from fastapi.testclient import TestClient
from eda.project_clients031 import edit,desktop_submit
from eda.web import create_app
from eda.spec import ValidationError
from test_engineering_project023 import fixture_spec
from test_workflow031 import req
class Clients(unittest.TestCase):
 def test_shared_api_and_desktop(self):
    with tempfile.TemporaryDirectory() as t:
      app=create_app(str(Path(t)/'db.sqlite'));client=TestClient(app);headers={'X-EDA-Token':app.state.local_token}
      for i,s in enumerate([req(5000.),req(8000.)]):
       a=desktop_submit(s,Path(t)/str(i));b=client.post('/api/project-workflow',headers=headers,json={'request':s});self.assertEqual(b.status_code,200,b.text);self.assertEqual(a['result'],b.json()['result']);self.assertEqual(a['provenance'],b.json()['provenance'])
      self.assertEqual(client.post('/api/project-workflow',json={'request':s}).status_code,403)
      self.assertGreaterEqual(client.post('/api/project-workflow',headers=headers,json={'request':{'kind':'unknown','project':{}}}).status_code,400)
      self.assertIn('parametric 3D editor',client.get('/project-workflow').text)
 def test_parametric_geometry_run_and_preview(self):
    s=dict(kind='engineering',project=fixture_spec());o,g=edit(s,{'radius_m':.003,'angular':40});self.assertGreater(g['volume_grade'],99.);self.assertEqual(s['project']['geometry']['radius_m'],.002)
    with self.assertRaises(ValidationError):edit(s,{'radius_m':-.001})
    with self.assertRaises(ValidationError):edit(s,{'kind':'frustum'})
    with tempfile.TemporaryDirectory() as t:
      app=create_app(str(Path(t)/'db.sqlite'));c=TestClient(app);r=c.post('/api/project-workflow',headers={'X-EDA-Token':app.state.local_token},json={'request':s,'changes':{'radius_m':.003,'angular':40},'include_view':True})
      self.assertEqual(r.status_code,200,r.text[:1000]);j=r.json();self.assertGreater(j['result']['energy_j'],0.);self.assertIn('computed_project_result',j['viewer_html']);self.assertAlmostEqual(j['geometry_verification']['volume_grade'],g['volume_grade'])
