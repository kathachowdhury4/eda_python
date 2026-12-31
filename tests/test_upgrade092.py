import unittest,tempfile,math,json,time,resource
from pathlib import Path
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from eda.upgrade091.fv3d import solve,FACES
from eda.upgrade092 import geometry,runtime
from eda.upgrade083.project import dispatch
from eda.upgrade081.runtime import execute

OUT=Path('reports/upgrade092')
def save(name,value):
    OUT.mkdir(parents=True,exist_ok=True);(OUT/(name+'.json')).write_text(json.dumps(value,indent=2,allow_nan=False))
def bc(kind='dirichlet',v=0.):return {f:dict(kind=kind,value=v) for f in FACES}
def params(n):return dict(shape=[n]*3,size=[1.]*3,conductivity=1.,source=1.,boundary=bc(),memory_bytes=600_000_000,tolerance=1e-10)
def sphere(r,center=[.5]*3):return dict(kind='sphere',center=center,rotation=np.eye(3).tolist(),radius=r)
def shell():return dict(kind='difference',left=sphere(.38),right=sphere(.22))
def project(n=16,steps=3):
    return dict(shape=[n]*3,size=[1.]*3,regions=[dict(material=1,solid=shell())],
                materials={'0':dict(conductivity=1.,capacity=2.,source=0.),'1':dict(conductivity=3.,capacity=4.,source=20.)},
                boundary=bc(v=300.),memory_bytes=700_000_000,tolerance=1e-9,max_iter=1000,initial=300.,dt=.001,steps=steps)
def direct(k,s,b):
    sh=k.shape;n=math.prod(sh);h=1/sh[0];A=lil_matrix((n,n));rhs=np.full(n,s*h**3)
    for ijk in np.ndindex(sh):
        i=np.ravel_multi_index(ijk,sh)
        for ax in range(3):
            for side in (-1,1):
                nb=list(ijk);nb[ax]+=side
                if 0<=nb[ax]<sh[ax]:
                    nb=tuple(nb);g=2*h/(1/k[ijk]+1/k[nb]);A[i,i]+=g;A[i,np.ravel_multi_index(nb,sh)]-=g
                else:
                    g=2*h*k[ijk];A[i,i]+=g;rhs[i]+=g*b[FACES[2*ax+(side>0)]]['value']
    return spsolve(A.tocsr(),rhs).reshape(sh)
class Test092(unittest.TestCase):
    def test_spectral_independent_sparse(self):
        n=8;p=params(n);k=np.random.default_rng(92).uniform(.25,4.,(n,)*3);p['conductivity']=k;p['boundary']['xmax']['value']=1.
        a=solve(**p,preconditioner='spectral');ref=direct(k,1.,p['boundary']);err=float(np.linalg.norm(np.array(a['field'])-ref)/np.linalg.norm(ref))
        self.assertLess(err,1e-8);self.assertLess(a['history'][0]['relative_balance'],1e-7)
        save('independent_sparse',dict(relative_error=err,iterations=a['history'][0]['iterations'],residual=a['history'][0]['residual'],conservation=a['history'][0]['relative_balance']))
    def test_spectral_acceleration(self):
        p=params(32);p['conductivity']=np.where(np.indices((32,)*3)[0]<16,1.,5.);p['tolerance']=1e-8
        a=solve(**p);b=solve(**p,preconditioner='spectral');ea=a['history'][0]['iterations'];eb=b['history'][0]['iterations']
        self.assertLess(eb,ea);self.assertLess(np.max(abs(np.array(a['field'])-np.array(b['field']))),1e-7)
        save('acceleration',dict(jacobi_iterations=ea,spectral_iterations=eb,iteration_speedup=ea/eb))
    def test_mixed_paired_and_transient(self):
        p=params(12);p['boundary']=bc('neumann');p['boundary']['xmin']=p['boundary']['xmax']={'kind':'dirichlet','value':0.}
        a=solve(**p,preconditioner='spectral');self.assertEqual(a['history'][0]['iterations'],1)
        p['boundary']=bc('neumann');a=solve(**p,preconditioner='spectral',initial=5.,capacity=2.,dt=.2,steps=3)
        self.assertAlmostEqual(a['maximum'],5.3,places=9)
        with self.assertRaises(ValueError):solve(**p,preconditioner='spectral')
    def test_million_cell_manufactured(self):
        n=100;p=params(n);p['conductivity']={'x':2.,'y':3.,'z':5.}
        x=(np.arange(n)+.5)/n;sin=np.sin(np.pi*x);u=sin[:,None,None]*sin[None,:,None]*sin[None,None,:];p['source']=10*math.pi**2*u
        got=[]
        t=time.perf_counter();a=solve(**p,preconditioner='spectral',return_field=False,_progress=lambda t,f,m:got.append(f));duration=time.perf_counter()-t
        err=float(np.linalg.norm(got[0]-u)/np.linalg.norm(u));self.assertLess(err,.001);self.assertLessEqual(a['history'][0]['iterations'],2)
        save('million_cell',dict(cells=n**3,relative_error=err,accuracy_grade=100*(1-err),seconds=duration,rss_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,history=a['history']))
    def test_hollow_geometry_convergence(self):
        rows=[]
        exact=4*math.pi/3*(.38**3-.22**3)
        for n in (24,48,80):
            r=geometry.model([n]*3,[1.]*3,[dict(material=1,solid=shell())]);m=r['surface'];self.assertTrue(m['watertight']);er=abs(m['volume_m3']-exact)/exact
            rows.append(dict(n=n,volume=m['volume_m3'],error=er,watertight=m['watertight'],grade=100*(1-er)))
        self.assertLess(rows[-1]['error'],.01);save('hollow_geometry',rows)
    def test_boolean_material_and_rotated(self):
        theta=np.pi/6;R=[[math.cos(theta),-math.sin(theta),0],[math.sin(theta),math.cos(theta),0],[0,0,1]]
        box=dict(kind='box',center=[.5]*3,rotation=R,half_size=[.2,.1,.15])
        cylinder=dict(kind='cylinder',center=[.5]*3,rotation=np.eye(3).tolist(),radius=.06,half_height=.3)
        regions=[dict(material=1,solid=box),dict(material=2,solid=dict(kind='intersection',left=box,right=cylinder))]
        r=dispatch(dict(kind='depth92',parameters=dict(operation='geometry.material_csg',parameters=dict(shape=[64]*3,size=[1.]*3,regions=regions))))['result']
        vol=r['material_volumes_m3'];self.assertLess(abs(vol['1']+vol['2']-.024)/.024,.06);self.assertGreater(vol['2'],0)
        save('rotated_material',r)
    def test_actual_restart_and_tamper(self):
        p=project();withdir=tempfile.TemporaryDirectory()
        with withdir as d:
            root=Path(d);a=runtime.restartable(p,root/'restart',stop_after=1);self.assertEqual(a['status'],'checkpointed')
            b=runtime.restartable(p,root/'restart');c=runtime.restartable(p,root/'full');self.assertEqual(b['resumed_from'],1)
            with np.load(root/'restart'/b['frames'][-1]['file']) as z,np.load(root/'full'/c['frames'][-1]['file']) as y:
                self.assertTrue(np.array_equal(z['temperature_K'],y['temperature_K']));self.assertGreater(z['temperature_K'].max(),300)
            (root/'restart'/b['frames'][0]['file']).write_bytes(b'tampered')
            with self.assertRaises(ValueError):runtime.restartable(p,root/'restart')
            save('restart',dict(steps=b['steps'],resumed_from=b['resumed_from'],bitwise_equal=True,tamper_rejected=True))
    def test_live_large_field_export(self):
        p=project(100,2)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)/'live';r=execute(dict(engine='material_diffusion',parameters=p),root);self.assertEqual(r['status'],'completed',r)
            with np.load(root/r['latest']['full_field']) as z:self.assertEqual(z['temperature_K'].size,100**3);self.assertEqual(z['material_id'].shape,(100,)*3)
            preview=json.loads((root/r['latest']['file']).read_text());self.assertLess(preview['sample_count'],15000);self.assertTrue((root/'viewer.html').exists())
            manifest=json.loads((root/'manifest.json').read_text());self.assertEqual(manifest[r['latest']['full_field']],runtime.digest(root/r['latest']['full_field']))
            save('live_large',dict(cells=100**3,frames=r['frames'],preview_points=preview['sample_count'],manifest_verified=True,history=r['summary']['history'] if 'history' in r['summary'] else r['latest']['metrics']))
    def test_exact_brep_step_and_partition(self):
        from eda.upgrade092.brep import compare
        with tempfile.TemporaryDirectory() as d:
            rows=compare([64]*3,[1.]*3,[dict(material=1,solid=shell()),dict(material=2,solid=sphere(.22))],Path(d)/'step')
            exact=4*math.pi/3*(.38**3-.22**3)
            self.assertAlmostEqual(rows['materials'][0]['brep_volume_m3'],exact,places=9)
            for r in rows['materials']:
                self.assertLess(r['relative_error'],.02);self.assertLess(r['step_roundtrip_relative_error'],1e-7)
            save('brep_step',rows)
    def test_binary_cell_export(self):
        import xml.etree.ElementTree as ET,base64,struct
        from eda.upgrade081.vtk import export
        p=project(12,1)
        with tempfile.TemporaryDirectory() as d:
            r=runtime.restartable(p,d)
            f=Path(d)/r['frames'][0]['file'];suffix,raw=export(f);self.assertEqual(suffix,'.vtr')
            root=ET.fromstring(raw);piece=root.find('./RectilinearGrid/Piece')
            self.assertEqual(piece.attrib['Extent'],'0 12 0 12 0 12')
            el=piece.find("./CellData/DataArray[@Name='temperature_K']");b=base64.b64decode(el.text)
            self.assertEqual(struct.unpack('<Q',b[:8])[0],12**3*8)
            with np.load(f) as z:self.assertTrue(np.array_equal(np.frombuffer(b[8:],dtype='<f8'),z['temperature_K'].transpose(2,1,0).ravel()))
            save('binary_vtk',dict(cells=12**3,field_exact=True,cell_data=True))
    def test_nonlinear_electrothermal(self):
        from eda.upgrade092.coupled import solve_coupled
        n=16;e=bc('neumann');e['xmin']={'kind':'dirichlet','value':0.};e['xmax']={'kind':'dirichlet','value':10.}
        t=bc('neumann');t['xmin']=t['xmax']={'kind':'dirichlet','value':300.}
        kw=dict(shape=[n]*3,size=[1.]*3,sigma0=2.,k0=2.,alpha_sigma=0.,alpha_k=0.,reference_K=300.,electrical_boundary=e,thermal_boundary=t)
        r=solve_coupled(**kw);x=(np.arange(n)+.5)/n;ref=300+50*x*(1-x)
        err=float(np.max(abs(np.array(r['temperature_K'])[:,0,0]-ref))/12.5);self.assertLess(err,.005)
        kw.update(alpha_sigma=.02,alpha_k=.01);q=solve_coupled(**kw)
        self.assertLess(np.max(q['temperature_K']),np.max(r['temperature_K']));self.assertLess(q['history'][-1]['fixed_point_relative_defect'],1e-7);self.assertLess(q['history'][-1]['power_balance'],1e-6)
        save('nonlinear_coupled',dict(analytic_relative_rise_error=err,linear_max_K=float(np.max(r['temperature_K'])),nonlinear_max_K=float(np.max(q['temperature_K'])),history=q['history']))
    def test_cli_recovery(self):
        import subprocess,sys
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);doc=root/'case.json';doc.write_text(json.dumps(project(8,2)));out=root/'run'
            cmd=[sys.executable,'-m','eda.upgrade092.cli','run',str(doc),str(out)]
            a=json.loads(subprocess.check_output(cmd+['--stop-after','1']));b=json.loads(subprocess.check_output(cmd))
            self.assertEqual(a['status'],'checkpointed');self.assertEqual(b['status'],'completed')
            self.assertEqual(b['resumed_from'],1)
    def test_budget_and_geometry_validation(self):
        p=project();p['memory_bytes']=1
        with self.assertRaises(ValueError):runtime.validate(p)
        s=sphere(.2);s['rotation']=[[2,0,0],[0,1,0],[0,0,1]]
        with self.assertRaises(ValueError):geometry.model([8]*3,[1.]*3,[dict(material=1,solid=s)])
if __name__=='__main__':unittest.main()
