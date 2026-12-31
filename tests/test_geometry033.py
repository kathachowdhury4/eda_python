"""Remaining scoped 3D assembly, import and conformity scale/refinement evidence."""
import unittest,copy,time,json,math,resource,platform,tempfile
from pathlib import Path
from eda.brep_assembly029 import inspect
from eda.orthogonal_mesh import build,write_gmsh
from eda.mesh_import import read_gmsh22
from eda.orthogonal_reference import verification
from eda.project_benchmark020 import GEOMETRY,parameters
from eda.simulation_project import solve_project,DEFAULT
from eda.cylindrical_mesh import build as cylinder,reference_geometry
from eda.workflow031 import verify
class Geometry033(unittest.TestCase):
 def run_case(self,c,size,fn,grade):
    t=time.perf_counter();x=fn();r={'capability':c,'size':size,'grade':grade(x),'seconds':time.perf_counter()-t,'rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'host':platform.machine()};self.assertGreaterEqual(r['grade'],95.);print('SCALE033',json.dumps(r),flush=True);self.last=r;return x
 def alias(self,*caps):
    for c in caps:print('SCALE033',json.dumps(dict(self.last,capability=c,shared_case=self.last['capability'])),flush=True)
 def test_brep_step_and_healing(self):
    with tempfile.TemporaryDirectory() as t:
      for n in (8,24):
       parts=[dict(name='box'+str(j),material='silicon',kind='box',size_m=[.001,.001,.001],translation_m=[j*.002,0.,0.],rotation_z_deg=0.) for j in range(n)]
       # Two intentional coincident solids, differently named, must be healed.
       parts += [dict(parts[0],name='dup0'),dict(parts[-1],name='dup1')]
       p=Path(t)/str(n)
       def grade(x):
        self.assertEqual(x['part_count'],n);self.assertEqual(x['step_roundtrip_solid_count'],n);self.assertEqual(len(x['removed_duplicates']),2);self.assertTrue(verify(p)['verified'])
        return 100*(1-abs(x['volume_m3']/(n*1e-9)-1))
       self.run_case('BRep assembly',n,lambda:inspect(dict(parts=parts,heal_duplicates=True,overlap_tolerance_m3=0.),p),grade);self.alias('STEP geometry exchange','CAD healing')
 def test_import_multimaterial_mesh(self):
    with tempfile.TemporaryDirectory() as t:
      for h in (.0005,.00025):
       s=copy.deepcopy(GEOMETRY);s['max_cell_m']=h
       def f():
        m=build(s);p=Path(t)/f'{h}.msh';write_gmsh(m,p);z,prov=read_gmsh22(p,1.);self.assertEqual(z,m);return solve_project(parameters(z))
       self.run_case('Imported tetrahedral mesh',int(6e-9/h**3*6),f,lambda r:100*(1-abs(r['metrics']['joule_power_w']/.3-1)))
       s=dict(boxes=[dict(min_m=[0.,0.,0.],max_m=[.002,.002,.001],material='a'),dict(min_m=[0.,0.,.001],max_m=[.002,.002,.002],material='b')],max_cell_m=h)
       def g():
        m=build(s);r=verification(s,m);return r
       self.run_case('Multi-material conformity',int(8e-9/h**3*6),g,lambda r:100*(1-max(abs(r['materials'][x]['mesh_volume_m3']/4e-9-1) for x in ('a','b'))));self.alias('Layered solid stack')
 def test_automatic_curved_mesh(self):
    for n in (48,96):
      self.run_case('Automatic curved mesh',n*4*5,lambda:reference_geometry(cylinder(.002,.004,n,4,5,['a']*5,.0005),.002,.004,.0005),lambda r:r['volume_grade'])
