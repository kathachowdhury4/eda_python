import unittest,tempfile,math,json,os,subprocess,sys,shutil,hashlib,base64,struct
from pathlib import Path
import numpy as np
from eda.upgrade093.mesh import csg_mesh,mesh_step
from eda.upgrade093.fem import boundary_nodes,solve
from eda.upgrade093.workflow import calculate,run
from eda.upgrade083.project import dispatch
OUT=Path('reports/upgrade093')
def save(name,obj):
    OUT.mkdir(exist_ok=True,parents=True);(OUT/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False))
R=np.eye(3).tolist()
def sphere(r,c=[.5]*3):return dict(kind='sphere',center=c,rotation=R,radius=r)
def box(h,c=[.5]*3):return dict(kind='box',center=c,rotation=R,half_size=h)
def cyl(r,h):return dict(kind='cylinder',center=[.5]*3,rotation=R,radius=r,half_height=h)
def regions(s):return [dict(material=1,solid=s)]
def hollow():return dict(kind='difference',left=sphere(.38),right=sphere(.22))
def poly(*terms):return {'kind':'polynomial','terms':[list(t) for t in terms]}
class Test093(unittest.TestCase):
    def test_nonconvex_curved_mesh(self):
        rows=[]
        for order in (1,2):
            m=csg_mesh([1.]*3,regions(hollow()),.13,order=order,include_arrays=False);q=m['metrics'];exact=4*math.pi/3*(.38**3-.22**3)
            err=abs(q['material_volume_m3']['1']-exact)/exact;self.assertGreater(q['elements'],100);self.assertGreater(q['minimum_sampled_jacobian'],0);rows.append(dict(error=err,**q))
        self.assertLess(rows[1]['error'],.03);self.assertLess(rows[1]['error'],rows[0]['error']);save('hollow_curved',rows)
    def test_multimaterial_fragment(self):
        # Embedded dielectric sphere, separate outer CAD volume and shared interface.
        m=csg_mesh([1.]*3,[dict(material=1,solid=box([.5]*3)),dict(material=2,solid=sphere(.27))],.20,order=2)
        q=m['metrics'];self.assertGreater(q['interface_faces'],0);self.assertEqual({tuple(sorted(x)) for x in m['interface_materials']},{(1,2)})
        self.assertLess(abs(sum(q['material_volume_m3'].values())-1),1e-6)
        self.assertLess(q['cad_volume_relative_error']['2'],.03);save('multimaterial',q)
    def test_nonconvex_through_hole(self):
        m=csg_mesh([1.]*3,regions(dict(kind='difference',left=box([.5]*3),right=cyl(.2,.7))),.2,order=2,include_arrays=False)
        q=m['metrics'];self.assertLess(abs(q['material_volume_m3']['1']-(1-math.pi*.2**2)),.01);save('through_hole',q)
    def test_quadratic_anisotropy(self):
        m=csg_mesh([1.]*3,regions(box([.5]*3)),.25,order=2);x=np.asarray(m['nodes']);u=(x*x).sum(1)
        q=calculate(m,{'1':[[2.,.3,0],[.3,3.,0],[0,0,4.]]},-18.,poly((2,0,0,1),(0,2,0,1),(0,0,2,1)))
        e=float(np.linalg.norm(np.asarray(q['field'])-u)/np.linalg.norm(u));self.assertLess(e,1e-9);save('quadratic_anisotropy',dict(relative_error=e,residual=q['residual_history'][-1],mesh=m['metrics']))
    def test_nonlinear_manufactured(self):
        m=csg_mesh([1.]*3,regions(box([.5]*3)),.33,order=2);x=np.asarray(m['nodes']);ref=1+x[:,0]
        # -laplacian(u)+3*u^3 = 3+9x+9x²+3x³
        q=calculate(m,{'1':1.},{'terms':[[0,0,0,3],[1,0,0,9],[2,0,0,9],[3,0,0,3]]},poly((0,0,0,1),(1,0,0,1)),reaction=3.)
        e=float(np.linalg.norm(np.asarray(q['field'])-ref)/np.linalg.norm(ref));self.assertLess(e,1e-8);self.assertGreater(q['iterations'],1);save('nonlinear_newton',dict(relative_error=e,residual_history=q['residual_history'],iterations=q['iterations']))
    def test_pipeline_vtk(self):
        import xml.etree.ElementTree as ET
        doc={'geometry':dict(size=[1.]*3,regions=regions(box([.5]*3)),mesh_size=.4,order=2),'physics':dict(conductivity={'1':1.},source=0.,boundary={'kind':'opposite_faces','axis':0,'minimum':0.,'maximum':1.})}
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)/'out';r=run(doc,root);manifest=json.loads((root/'manifest.json').read_text());self.assertEqual(manifest['solution.vtu'],hashlib.sha256((root/'solution.vtu').read_bytes()).hexdigest())
            with np.load(root/'mesh.npz') as m,np.load(root/'solution.npz') as s:
                x=m['nodes'];u=s['field'];e=float(np.max(abs(u-x[:,0])));self.assertLess(e,1e-8);self.assertEqual(m['tets'].shape[1],10)
            xml=ET.parse(root/'solution.vtu');el=xml.find(".//DataArray[@Name='types']");a=base64.b64decode(el.text);self.assertTrue(all(v==24 for v in a[8:]));save('pipeline',dict(error=e,mesh=r['mesh'],physics=r['physics'],vtk_type=24,manifest=True))
    def test_local_size_field(self):
        m=csg_mesh([1.]*3,regions(box([.5]*3)),.25,order=1,size_fields=[dict(minimum=[0,0,0],maximum=[.35,.35,.35],size=.065,transition=.1)])
        x=np.asarray(m['nodes']);t=np.asarray(m['tets']);p=x[t];c=p.mean(1)
        edge=np.linalg.norm(p[:,1]-p[:,0],axis=1)
        near=edge[(c<.25).all(1)];far=edge[(c>.7).all(1)]
        self.assertGreater(len(near),20);self.assertGreater(len(far),5);self.assertLess(float(np.median(near)),float(np.median(far))*.65)
        save('local_sizing',dict(near_median_m=float(np.median(near)),far_median_m=float(np.median(far)),near_elements=len(near),far_elements=len(far),metrics=m['metrics']))
    def test_invalid_material_and_schema(self):
        with self.assertRaises(Exception):csg_mesh([1.]*3,regions(sphere(-.1)),.1)
        with self.assertRaises(Exception):dispatch({'kind':'depth93','parameters':{'operation':'geometry.conformal_mesh','parameters':{'size':[1.]*3,'regions':regions(sphere(.1)),'mesh_size':-1}}})
    def test_distributed_conformal_fem(self):
        from eda.upgrade093.distributed_fem import prepare
        if not shutil.which('mpiexec') or subprocess.run(['/usr/bin/python3','-c','import scipy,mpi4py'],capture_output=True).returncode:self.skipTest('MPI runtime unavailable')
        mesh=csg_mesh([1.]*3,[dict(material=1,solid=box([.5]*3)),dict(material=2,solid=sphere(.25))],.22,order=2)
        # Linear harmonic potential in equal materials; interface mesh shared.
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);m=prepare(mesh,{'1':1.,'2':1.},0.,poly((1,0,0,1)),4,root/'partition')
            cmd=['mpiexec','--allow-run-as-root','--oversubscribe','-n','4','/usr/bin/python3','-m','eda.upgrade093.distributed_fem',str(root/'partition'),str(root/'output')]
            p=subprocess.run(cmd,capture_output=True,text=True,timeout=180,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
            self.assertEqual(p.returncode,0,p.stderr);r=json.loads((root/'output'/'manifest.json').read_text())
            x=np.asarray(mesh['nodes']);u=np.zeros(len(x))
            with np.load(root/'partition'/'boundary.npz') as f:u[f['fixed']]=f['values']
            for a in r['partitions']:
                file=root/'output'/a['file'];self.assertEqual(hashlib.sha256(file.read_bytes()).hexdigest(),a['sha256'])
                with np.load(file) as f:u[f['node_ids']]=f['field']
            self.assertLess(np.max(abs(u-x[:,0])),1e-7);self.assertLess(r['residual'],3e-9);self.assertTrue(any(a['ghosts']>0 for a in r['partitions']))
            save('distributed_conformal_fem',dict(maximum_error=float(np.max(abs(u-x[:,0]))),mesh=mesh['metrics'],**r))
    def test_global_spectral_mpi(self):
        if not shutil.which('mpiexec') or subprocess.run(['/usr/bin/python3','-c','import scipy,mpi4py'],capture_output=True).returncode:self.skipTest('MPI runtime unavailable')
        rows=[]
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);doc=root/'case.json'
            for n,ranks,contrast in ((35,3,0.),(100,4,.5),(100,8,.5)):
                doc.write_text(json.dumps(dict(shape=[n,n+1,n+2],size=[1.,1.1,.9],backend='cpu',contrast=contrast,preconditioner='spectral_global',tolerance=1e-9)))
                out=root/f'out{ranks}'
                cmd=['mpiexec','--allow-run-as-root','--oversubscribe','-n',str(ranks),'/usr/bin/python3','-m','eda.upgrade093.distributed',str(doc),str(out)]
                p=subprocess.run(cmd,capture_output=True,text=True,timeout=180,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
                self.assertEqual(p.returncode,0,p.stderr);r=json.loads((out/'manifest.json').read_text());self.assertLess(r['relative_residual'],3e-9);self.assertLess(r['relative_manufactured_error'],.002)
                if contrast==0:self.assertEqual(r['iterations'],1)
                rows.append(r)
            self.assertEqual(rows[-1]['iterations'],rows[-2]['iterations'])
        save('global_spectral_mpi',rows)
    def test_mpi_partition_solver(self):
        if not shutil.which('mpiexec') or not Path('/usr/bin/python3').exists():self.skipTest('MPI runtime unavailable')
        probe=subprocess.run(['/usr/bin/python3','-c','import numpy,scipy,mpi4py'],capture_output=True)
        if probe.returncode:self.skipTest('MPI Python dependencies unavailable')
        rows=[]
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);doc=root/'case.json'
            for ranks,n,contrast in ((1,32,.5),(2,32,.5),(4,160,.5),(8,160,.5)):
                doc.write_text(json.dumps(dict(shape=[n]*3,size=[1.]*3,backend='cpu',contrast=contrast,preconditioner='spectral_block',tolerance=1e-9)))
                out=root/f'out{ranks}'
                cmd=['mpiexec','--allow-run-as-root','--oversubscribe','-n',str(ranks),'/usr/bin/python3','-m','eda.upgrade093.distributed',str(doc),str(out)]
                p=subprocess.run(cmd,capture_output=True,text=True,timeout=180,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
                self.assertEqual(p.returncode,0,p.stderr);r=json.loads((out/'manifest.json').read_text());self.assertEqual(r['ranks'],ranks);self.assertEqual(sum(a['cells'] for a in r['rank_partitions']),n**3);self.assertLess(r['relative_manufactured_error'],.01);self.assertLess(r['relative_residual'],3e-9);self.assertLess(r['relative_conservation'],1e-7)
                fields=[]
                for item in r['rank_partitions']:
                    f=out/item['file'];self.assertEqual(hashlib.sha256(f.read_bytes()).hexdigest(),item['sha256'])
                    with np.load(f) as z:fields.append(z['field'])
                if ranks==1:ref=np.concatenate(fields)
                if ranks==2:self.assertLess(np.linalg.norm(np.concatenate(fields)-ref)/np.linalg.norm(ref),1e-7)
                if ranks==4:large_ref=np.concatenate(fields)
                if ranks==8:self.assertLess(np.linalg.norm(np.concatenate(fields)-large_ref)/np.linalg.norm(large_ref),1e-7)
                rows.append(r)
            # Fail closed with actual absent CUDA; the test does not claim GPU execution.
            doc.write_text(json.dumps(dict(shape=[8]*3,size=[1.]*3,backend='cuda')))
            p=subprocess.run(['mpiexec','--allow-run-as-root','-n','1','/usr/bin/python3','-m','eda.upgrade093.distributed',str(doc),str(root/'gpu')],capture_output=True,text=True,timeout=60)
            if p.returncode:self.assertIn('CUDA unavailable',p.stderr)
            rows.append(dict(cuda_executed=p.returncode==0,no_silent_fallback=p.returncode!=0))
        save('mpi',rows)
if __name__=='__main__':unittest.main()
