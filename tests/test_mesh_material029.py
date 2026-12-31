import copy,tempfile,unittest,json,hashlib,math
import numpy as np
from pathlib import Path
from eda.simulation_project import DEFAULT,prepare_project
from eda.mesh_material029 import prism,card_thermal,ThermalCard,partition
from eda.engineering_project import execute
from eda.spec import ValidationError
def project():
 p=copy.deepcopy(DEFAULT);p['mesh']=[2,2,3];p['temperature_k']={'z_min':300.,'z_max':340.};p['analytic_reference']=False;return p
class MeshMaterial(unittest.TestCase):
 def test_prism_exact_and_refinement(self):
    p=project();p['layers'].append(dict(p['layers'][0],name='other',k_w_mk=7.,thickness_m=.001))
    for n,g in ((2,1.),(4,1.5)):
      p['mesh']=[n,n,n];a=prism(p,dict(growth_ratio=g,analytic_reference=True));A=p['width_m']*p['depth_m'];ex=A*40/sum(l['thickness_m']/l['k_w_mk'] for l in p['layers'])
      self.assertAlmostEqual(a['analytic_references']['actual_heat_w']/ex,1.,places=9);self.assertGreater(a['metrics']['minimum_jacobian'],0);self.assertAlmostEqual(a['metrics']['energy_balance_error_w'],0.,places=9)
      self.assertAlmostEqual(a['metrics']['volume_m3'],A*sum(l['thickness_m'] for l in p['layers']),places=12)
      if g>1:self.assertAlmostEqual(a['metrics']['layer_max_m']/a['metrics']['layer_min_m'],g**(n-1)*2,places=8)
    with self.assertRaises(ValidationError):prism(p,dict(growth_ratio=.8,analytic_reference=True))
 def test_card_integral_inverse_and_thermal(self):
    card=[[280.,2.],[320.,4.],[360.,3.]];c=ThermalCard(card)
    self.assertAlmostEqual(float(c.integral(340.)),195.)
    for x in (280.,300.,320.,340.,360.):self.assertAlmostEqual(float(c.inverse(c.integral(x))),x,places=11)
    p=project()
    for n in (2,4):
      p['mesh']=[n,n,n];r=card_thermal(p,dict(material_card=card,analytic_reference=True));A=p['width_m']*p['depth_m'];L=p['layers'][0]['thickness_m'];expected=A*(70.+75.)/L
      self.assertAlmostEqual(r['analytic_references']['actual_heat_w']/expected,1.,places=9);self.assertLess(r['metrics']['energy_balance_error_w'],1e-8)
    for bad in ([[300,1],[300,2]],[[200,-1],[400,2]],[[310,1],[400,2]]):
      with self.assertRaises(ValidationError):card_thermal(p,dict(material_card=bad,analytic_reference=True))
 def test_partition_independent_and_halo(self):
    p=project();c=prepare_project(p,True);v,t=c['v'],c['t']
    for n in (2,5,7):
      r=partition(v,t,n);self.assertEqual(r,partition(v,t,n));ids=[i for q in r['partitions'] for i in q['owned_cells']];self.assertEqual(sorted(ids),list(range(len(t))))
      owner=r['owner'];expected=[set() for _ in range(n)];cut=0
      for a in range(len(t)):
       for b in range(a+1,len(t)):
        if owner[a]!=owner[b] and len(set(t[a])&set(t[b]))==3:expected[owner[a]].add(b);expected[owner[b]].add(a);cut+=1
      self.assertEqual(cut,r['interface_faces']);self.assertEqual([sorted(x) for x in expected],[x['ghost_cells'] for x in r['partitions']])
      self.assertAlmostEqual(sum(x['owned_volume_m3'] for x in r['partitions']),p['width_m']*p['depth_m']*p['layers'][0]['thickness_m'],places=12)
    with self.assertRaises(ValidationError):partition(v,t,0)
 def test_exports(self):
    p=project()
    with tempfile.TemporaryDirectory() as tmp:
     for a,d in [('prism_thermal',dict(growth_ratio=1.2,analytic_reference=True)),('card_thermal',dict(material_card=[[280,2],[360,5]],analytic_reference=True)),('mesh_partition',dict(parts=3))]:
      dest=Path(tmp)/a;execute(dict(geometry={'kind':'embedded'},project=p,analysis=a,controls=d),dest)
      for f,h in json.loads((dest/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
