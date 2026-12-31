import unittest,math,json,hashlib,base64,tempfile,copy,random,datetime,time
from pathlib import Path
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade091 import fv3d,ecu,assessment,foundry
from eda.signoff import canonical,file_digest
from eda.upgrade090.evidence import ROLES
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat

OUT=Path('reports/upgrade091')
def save(name,o):
    OUT.mkdir(parents=True,exist_ok=True);(OUT/(name+'.json')).write_text(json.dumps(o,indent=2,allow_nan=False))
def run(op,**kw):return dispatch({'kind':'depth91','parameters':{'operation':op,'parameters':kw}})['result']
def bc(kind='dirichlet',value=0):return {f:{'kind':kind,'value':value} for f in fv3d.FACES}
def params(n=12):return dict(shape=[n]*3,size=[1.]*3,conductivity=1.,source=0.,boundary=bc(),memory_bytes=100_000_000)
def sine(n):
    axis=(np.arange(n)+.5)/n;X,Y,Z=np.meshgrid(axis,axis,axis,indexing='ij');return np.sin(np.pi*X)*np.sin(np.pi*Y)*np.sin(np.pi*Z)
def err(y,x):return float(np.linalg.norm(np.asarray(y)-x)/np.linalg.norm(x))
def pub(k):return base64.b64encode(k.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)).decode()
def sign(root,filename,m,key):
    (root/filename).write_text(json.dumps(m));(root/'signature.txt').write_text(base64.b64encode(key.sign(canonical(m))).decode())
def external(root,k,requirement,design,roles,organization='TEST ONLY'):
    root.mkdir();a=[]
    for role in sorted(ROLES[requirement]):
        path=root/(role+'.json');v=roles.get(role,{'research_fixture':True,'role':role})
        path.write_bytes(v if isinstance(v,bytes) else json.dumps(v).encode());a.append(dict(role=role,path=path.name,sha256=file_digest(path)))
    m=dict(schema='eda.external-gap.v1',requirement=requirement,authority='test',organization=organization,kind='research_fixture',design_sha256=design,reviewer='independent',grade=100,artifacts=a,scope='test fixture only')
    sign(root,'evidence.json',m,k);return m

class Test091(unittest.TestCase):
    def test_3d_manufactured(self):
        rows=[]
        for n in (8,16,32):
            p=params(n);u=sine(n);p.update(source=(3*math.pi**2*u).tolist());r=run('field.solve',**p);e=err(r['field'],u)
            self.assertLess(e,.05);self.assertLess(r['history'][-1]['relative_balance'],1e-7)
            rows.append(dict(n=n,cells=n**3,error=e,grade=100*(1-e),history=r['history'],estimated_peak_working_bytes=r['estimated_peak_working_bytes']))
        self.assertGreater(math.log(rows[0]['error']/rows[1]['error'],2),1.9)
        self.assertGreater(math.log(rows[1]['error']/rows[2]['error'],2),1.9);save('manufactured3d',rows)
    def test_anisotropic(self):
        n=16;p=params(n);u=sine(n);p.update(conductivity={'x':2.,'y':3.,'z':5.},source=(10*math.pi**2*u).tolist());r=run('field.solve',**p);e=err(r['field'],u);self.assertLess(e,.01);save('anisotropic',dict(error=e,grade=100*(1-e),history=r['history']))
    def test_layer_and_robin(self):
        n=12;p=params(n);b=bc('neumann');b['xmin']={'kind':'dirichlet','value':0};b['xmax']={'kind':'robin','value':100.,'coefficient':4.}
        k=np.ones((n,n,n));k[n//2:]*=4;p.update(boundary=b,conductivity=k.tolist());r=run('field.solve',**p);q=100/(.5+.5/4+1/4);x=(np.arange(n)+.5)/n;ref=q*np.where(x<=.5,x,.5+(x-.5)/4)
        e=err(r['field'],np.broadcast_to(ref[:,None,None],k.shape));self.assertLess(e,1e-8);self.assertAlmostEqual(r['history'][0]['outward_flux']['xmin'],q,places=7);self.assertAlmostEqual(r['history'][0]['outward_flux']['xmax'],-q,places=7);save('layer_robin',dict(error=e,grade=100*(1-e),history=r['history']))
    def test_transient(self):
        n=16;p=params(n);u=sine(n);p.update(capacity=1.,initial=u.tolist(),dt=.0005,steps=40);r=run('field.solve',**p);ref=u*np.exp(-3*math.pi**2*.02);e=err(r['field'],ref)
        self.assertLess(e,.015);self.assertLess(max(x['relative_balance'] for x in r['history']),1e-7);save('transient3d',dict(error=e,grade=100*(1-e),history=r['history']))
    def test_adiabatic(self):
        n=8;p=params(n);p.update(boundary=bc('neumann'),capacity=2.,initial=300,source=4.,dt=.1,steps=10);r=run('field.solve',**p)
        self.assertAlmostEqual(r['minimum'],302,places=7);self.assertAlmostEqual(r['maximum'],302,places=7)
    def test_budget_and_gpu(self):
        p=params(8);p['memory_bytes']=1000;self.assertRaises(Exception,run,'field.solve',**p)
        p=params(8);p['backend']='cuda'
        try:
            import cupy as cp
            available=cp.cuda.runtime.getDeviceCount()>0
        except Exception:available=False
        if available:
            p['source']=(3*math.pi**2*sine(8)).tolist();r=run('field.solve',**p);self.assertEqual(r['backend'],'cuda');e=err(r['field'],sine(8));self.assertLess(e,.05);save('gpu',dict(executed=True,error=e,grade=100*(1-e),device=r['device']))
        else:
            with self.assertRaisesRegex(Exception,'CUDA device/runtime unavailable'):run('field.solve',**p)
            save('gpu',dict(executed=False,reason='CUDA runtime/device unavailable; no fallback or hardware qualification'))
    def test_mil_sil_hil(self):
        rng=random.Random(192);samples=[dict(tick=i+1,temperature_C=rng.choice([0,74,75,76,79,80,81,94,95,96,120]),valid=rng.random()>.1,reset=rng.random()<.3) for i in range(3000)]
        r=run('ecu.sil_mil',samples=samples);self.assertEqual(r['grade'],100);self.assertFalse(r['physical_hil_executed'])
        obs=[dict(**a,observed_s=a['tick']*.01+.002,uncertainty_s=.0001) for a in r['trace']]
        h=run('ecu.hil_compare',samples=samples,observations=obs,tick_period_s=.01,maximum_latency_s=.005);self.assertTrue(h['passed']);self.assertFalse(h['physical_provenance_verified'])
        obs[10]['alarm']=not obs[10]['alarm'];self.assertFalse(run('ecu.hil_compare',samples=samples,observations=obs,tick_period_s=.01,maximum_latency_s=.005)['passed']);r.pop('trace');save('ecu',dict(sil_mil=r,hil_fixture=h))
    def test_trace(self):
        r=[dict(id='R',owner='a',critical=True)];t=[dict(id='T',requirement='R',author='b')];s=[dict(test='T',status='passed',artifact_sha256='a'*64,reviewer='independent')]
        x=run('assessment.trace_audit',requirements=r,tests=t,results=s,independent_reviewers=['independent']);self.assertTrue(x['ready_for_independent_review']);self.assertFalse(x['certification_issued'])
        self.assertFalse(run('assessment.trace_audit',requirements=r,tests=t,results=s,independent_reviewers=['a'])['ready_for_independent_review'])
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);k=Ed25519PrivateKey.generate();trust=root/'trust';trust.write_text(json.dumps({'test':{'organization':'TEST ONLY','public_key':pub(k),'requirements':['096-10'],'kinds':['research_fixture']}}));trace=root/'trace.json';proof=b'fixture test outcome';s[0]['artifact_sha256']=hashlib.sha256(proof).hexdigest();data=dict(design_sha256='b'*64,requirements=r,tests=t,results=s,independent_reviewers=['independent'],artifact_paths={'T':'result.txt'});trace.write_text(json.dumps(data))
            external(root/'assessment',k,'096-10','b'*64,{'assessment_scope':trace.read_bytes()});(root/'assessment'/'result.txt').write_bytes(proof)
            out=assessment.review_release(root/'assessment',trust,'096-10','b'*64,trace);self.assertFalse(out['eligible_for_release_review']);self.assertTrue(out['trace']['ready_for_independent_review']);save('assessment',out)
            trace.write_text(json.dumps(dict(data,independent_reviewers=['a'])))
            with self.assertRaises(Exception):assessment.review_release(root/'assessment',trust,'096-10','b'*64,trace)
    def test_signed_deck(self):
        from validate_upgrade083 import layout_fixture
        layout=layout_fixture();design={k:v for k,v in layout.items() if k!='rules'};design['dbu_m']=1e-9;rules=layout['rules']
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);pdk=root/'pdk';pdk.mkdir();k=Ed25519PrivateKey.generate();u=Ed25519PrivateKey.generate()
            roles={'technology':{'schema':'eda.manhattan.technology.v1','dbu_m':1e-9,'layers':{'M1':1,'M2':2,'V1':3}},'drc':{'schema':'eda.manhattan.drc.v1','rules':rules},'lvs':{'schema':'eda.manhattan.terminal-lvs.v1'},'models':{},'liberty':{},'pex':{},'corners':{}}
            layers=set(map(int,rules['metals']))|set(map(int,rules['vias']));roles['technology']['layers']={f'L{x}':x for x in layers}
            art=[]
            for role,value in roles.items():
                f=pdk/(role+'.json');f.write_text(json.dumps(value));art.append(dict(role=role,path=f.name,sha256=file_digest(f)))
            m=dict(schema='eda.pdk.v1',authority='pdk',organization='TEST ONLY',process='synthetic',revision='R1',artifacts=art);sign(pdk,'pdk_manifest.json',m,k)
            policy=root/'policy.json';policy.write_text(json.dumps({'pdk':{'organization':'TEST ONLY','public_key':pub(k),'approved_processes':['synthetic']}}))
            trust=root/'authtrust.json';trust.write_text(json.dumps({'test':{'organization':'TEST ONLY','public_key':pub(u),'requirements':['084-01'],'kinds':['research_fixture']}}))
            f=root/'design.json';f.write_text(json.dumps(design));permission=dict(schema='eda.deck.authorization.v1',organization='TEST ONLY',process='synthetic',revision='R1',rule_deck_sha256=file_digest(pdk/'drc.json'),design_sha256=file_digest(f),permitted_operation='local_declarative_layout_verification',expires_utc=(datetime.datetime.now(datetime.timezone.utc)+datetime.timedelta(days=1)).isoformat());external(root/'auth',u,'084-01',file_digest(f),{'rule_deck':(pdk/'drc.json').read_bytes(),'license_authorization':permission})
            out=foundry.licensed_layout(pdk,policy,f,root/'auth',trust,'R1');self.assertTrue(out['verification']['passed']);self.assertFalse(out['eligible_for_review']);self.assertFalse(out['foundry_acceptance_issued']);save('signed_deck',out)
            with self.assertRaises(Exception):foundry.licensed_layout(pdk,policy,f,root/'auth',trust,'R2')
            (pdk/'drc.json').write_text('{}')
            with self.assertRaises(Exception):foundry.licensed_layout(pdk,policy,f,root/'auth',trust,'R1')
    def test_live_runtime(self):
        import xml.etree.ElementTree as ET
        from eda.upgrade091.runtime import DEFAULT
        from eda.upgrade081.runtime import Journal,validate_request
        from eda.upgrade081.vtk import export
        from eda.web import create_app
        from fastapi.testclient import TestClient
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);p=dict(DEFAULT,shape=[6]*3,steps=3)
            req={'engine':'fv_diffusion','parameters':p};validate_request(req)
            j=Journal(root/'j',req);out=j.run();self.assertEqual(out['status'],'completed',out);self.assertEqual(out['frames'],3)
            with np.load(j.root/'frame_0002.npz',allow_pickle=False) as f:
                self.assertEqual(f['temperature_K'].shape,(6,6,6));self.assertGreater(f['temperature_K'].max(),300)
            ext,data=export(j.root/'frame_0002.npz');self.assertEqual(ext,'.vtr');self.assertIsNotNone(ET.fromstring(data).find('.//PointData/DataArray'))
            m=json.loads((j.root/'manifest.json').read_text())
            self.assertTrue(all(file_digest(j.root/name)==h for name,h in m.items()))
            app=create_app(root/'test.sqlite');client=TestClient(app);auth={'X-EDA-Token':app.state.local_token}
            self.assertIn('Matrix-free 3D heat diffusion',client.get('/runtime-3d').text)
            r=client.post('/api/runtime-3d',json=req,headers=auth);self.assertEqual(r.status_code,201,r.text);ident=r.json()['id']
            for _ in range(120):
                status=client.get('/api/runtime-3d/'+ident).json()
                if status['status'] in ('completed','failed'):break
                time.sleep(.03)
            self.assertEqual(status['status'],'completed',status);self.assertEqual(status['frames'],3)
            self.assertEqual(client.get('/api/runtime-3d/'+ident+'/vtk/2').status_code,200)
            save('live_runtime',dict(status='completed',frames=3,shape=[6,6,6],npz=True,vtk=True,manifest_verified=True,api=True,viewer_route=True))
    def test_independent_heterogeneous(self):
        r=run('field.independent_reference',seed=91,cases=12);self.assertGreaterEqual(r['minimum_grade'],99.99);self.assertLess(r['maximum_relative_error'],1e-8);save('independent_heterogeneous',r)
    def test_scale_3d(self):
        n=64;p=params(n);u=sine(n);p.update(source=(3*math.pi**2*u).tolist(),memory_bytes=120_000_000);r=run('field.solve',**p);e=err(r['field'],u);self.assertLess(e,.001);self.assertLess(r['history'][0]['relative_balance'],1e-7);save('scale_3d',dict(cells=n**3,error=e,grade=100*(1-e),history=r['history'],estimated_peak_working_bytes=r['estimated_peak_working_bytes']))
    def test_maxwell_3d(self):
        from eda.upgrade083.higher_edge import cavity
        r=cavity(5);self.assertGreaterEqual(r['grade'],95);self.assertLess(r['power_balance'],1e-8);save('maxwell3d',r)
if __name__=='__main__':unittest.main()
