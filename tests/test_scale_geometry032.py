"""Explicit bounded scale and refinement benchmarks; resource peak is per process."""
import unittest,time,resource,platform,math,copy,json,tempfile
from pathlib import Path
from eda.cylindrical_mesh import build as cylinder,reference_geometry
from eda.frustum_mesh import frustum,verification as frustum_ref
from eda.rounded_rectangle_mesh import build as fillet,verification as fillet_ref
from eda.polygon_extrusion_mesh import build as polygon,verification as polygon_ref
from eda.orthogonal_mesh import build as orthogonal
from eda.orthogonal_reference import verification as orth_ref
from eda.simulation_project import DEFAULT,solve_project,prepare_project
from eda.mesh_material029 import partition,prism,card_thermal
from eda.advanced_mesh_project import hexa,anisotropic,adaptive
from eda.quadratic_thermal_project import solve as quadratic
from test_polygon_extrusion026 import outer,hole
from test_mesh_material029 import project
from test_quadratic_thermal027 import fixture
class Bench(unittest.TestCase):
 def record(self,cap,n,fn,grade):
    t=time.perf_counter();r=fn();dt=time.perf_counter()-t;g=grade(r);self.assertGreaterEqual(g,95.,cap);self.last=dict(capability=cap,size=n,grade=g,seconds=dt,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine());print('SCALE032',json.dumps(self.last),flush=True);return r
 def test_curved_geometry_mesh_scale(self):
    for n in (48,96):
      for ri,cap in [(0.,'Cylinder solid'),(.0005,'Annular via solid')]:
       def f():
        m=cylinder(.002,.004,n,4,5,['a']*5,ri);return reference_geometry(m,.002,.004,ri)
       self.record(cap,n*4*5,f,lambda x:100*(1-abs(x['mesh_volume_m3']/(math.pi*(.002**2-ri**2)*.004)-1)))
      self.record('Conical taper',n*4*5,lambda:frustum_ref(frustum(.002,.001,.003,n,4,5,['a']*5,.4),.002,.001,.003,.4),lambda x:x['volume_grade'])
    for n in (16,32):
      a=(.006,.004,.002,.001,n);self.record('Curved fillet',n*4*5,lambda:fillet_ref(fillet(*a,4,5,['a']*5),*a),lambda x:x['volume_grade'])
    for n in (2,3):
      self.record('Native layout extrusion',4**n*5,lambda:polygon_ref(polygon(outer,[hole],.002,n,5,['a']*5),outer,[hole],.002),lambda x:100*(1-abs(x['exact_planar_area_m2']/11e-6-1)) if x['volume_grade']>=99.99 else x['volume_grade'])
    for h in (.25,.125):
      s=dict(boxes=[dict(min_m=[0.,0.,0.],max_m=[2.,1.,1.],material='a'),dict(min_m=[1.,0.,0.],max_m=[2.,2.,1.],material='a')],max_cell_m=h)
      self.record('Orthogonal boolean fusion',int(3/h**3),lambda:orth_ref(s,orthogonal(s)),lambda x:100*(1-abs(x['mesh_volume_m3']/3.-1)))
 def test_structured_thermal_mesh_scale(self):
    for n in (6,10):
      p=project();p['mesh']=[n,n,n];p['layers'].append(dict(p['layers'][0],name='other',k_w_mk=7.,thickness_m=.001))
      A=p['width_m']*p['depth_m'];L=sum(x['thickness_m'] for x in p['layers']);ex=A*40/sum(x['thickness_m']/x['k_w_mk'] for x in p['layers'])
      self.record('Prism boundary layers',4*n**3,lambda:prism(p,dict(growth_ratio=1.2,analytic_reference=True)),lambda x:100*(1-abs(x['analytic_references']['actual_heat_w']/ex-1)))
      self.record('Hexahedral mesh',2*n**3,lambda:hexa(p,dict(analytic_reference=True)),lambda x:x['analytic_references']['grade'])
      c=prepare_project(p,True);r=self.record('Mesh partitioning',len(c['t']),lambda:partition(c['v'],c['t'],8),lambda x:100*(1-abs(x['total_volume_m3']/(A*L)-1)))
      self.assertEqual(sorted(j for a in r['partitions'] for j in a['owned_cells']),list(range(len(c['t']))))
      p=project();p['mesh']=[n,n,n];d=dict(material_card=[[280.,2.],[320.,4.],[360.,3.]],analytic_reference=True)
      self.record('Temperature-dependent material cards',6*n**3,lambda:card_thermal(p,d),lambda x:x['analytic_references']['grade'])
      p['temperature_k']={};d=dict(conductivity_tensors_w_mk={'Conductive solid':[[5,1,0],[1,3,.2],[0,.2,2]]},affine_boundary=dict(origin_k=300.,gradient_k_m=[170.,-80.,120.]),analytic_reference=True)
      self.record('Anisotropic materials',6*n**3,lambda:anisotropic(p,d),lambda x:x['analytic_references']['grade'])
    for n in (5,8):
      p,d=fixture();p['mesh']=[n,n,n];self.record('Second-order tetrahedra',6*n**3,lambda:quadratic(p,d),lambda x:x['analytic_references']['grade'])
 def test_coupled_and_convection_scale(self):
    for n in (6,10):
      p=copy.deepcopy(DEFAULT);p['mesh']=[n,n,n];p['analytic_reference']=True
      r=self.record('DC current conduction',6*n**3,lambda:solve_project(p),lambda x:min(a['grade'] for a in x['analytic_references'].values() if a['grade'] is not None))
      # Actual linear DC/conduction/elasticity metrics are independently referenced by the same coupled solve.
      for cap in ('Steady conduction','Linear elastic solid'):
       print('SCALE032',json.dumps(dict(self.last,capability=cap,shared_case='DC current conduction')),flush=True)
      p['analytic_reference']=False;p['voltage_v']={'x_min':0.,'x_max':0.};p['temperature_k']={'z_min':360.};p['convection']={'z_max':{'h_w_m2k':1800.,'ambient_k':300.}};A=p['width_m']*p['depth_m'];L=p['layers'][0]['thickness_m'];k=p['layers'][0]['k_w_mk'];ex=A*60/(L/k+1/1800)
      self.record('Convection boundary',6*n**3,lambda:solve_project(p),lambda x:100*(1-abs(x['metrics']['convection_out_w']/ex-1)))
