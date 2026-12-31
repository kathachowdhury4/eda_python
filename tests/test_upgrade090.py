import base64,hashlib,json,math,tempfile,unittest
from pathlib import Path
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade090.project import OPS
from eda.upgrade090.evidence import ROLES,assess_bundle
from eda.signoff import canonical
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat

def run(op,**p):return dispatch({'kind':'depth90','parameters':{'operation':op,'parameters':p}})['result']
OUT=Path('reports/upgrade090')
def save(name,x):
    OUT.mkdir(parents=True,exist_ok=True);(OUT/(name+'.json')).write_text(json.dumps(x,indent=2,allow_nan=False))

class Test090(unittest.TestCase):
    def test_xyce(self):
        rows=[]
        for R,C,v in [(1e3,1e-9,1.),(2e3,1e-9,1.2),(1e3,2e-9,1.8)]:
            r=run('external.xyce_rc',R=R,C=C,level=v,duration=5*R*C,step=R*C/200,threshold=v/2)
            self.assertGreaterEqual(r['grade'],95);self.assertLess(abs(r['reference_threshold_s']-r['local_threshold_s'])/(R*C),.01);rows.append(r)
        save('xyce_waveform',rows)
        et=run('external.xyce_electrothermal',ambient=300,Rth=10,conductance=.1,tempco=.01,maximum=2,points=21);self.assertGreaterEqual(et['grade'],95);save('xyce_electrothermal',et)
    def test_bsim3(self):
        ref=[run('external.bsim3_sweep',vth0=.42,u0=450,drain_v=d) for d in (.1,1.)]
        r=run('external.bsim3_calibrate',reference=ref,initial=[.35,350]);self.assertGreaterEqual(r['grade'],95);self.assertAlmostEqual(r['vth0'],.42,places=5);self.assertAlmostEqual(r['u0'],450,places=2);save('bsim3_calibration',r)
    def test_formal(self):
        rows=[]
        for op,dual in [('AND','NAND'),('OR','NOR'),('XOR','XNOR')]:
            for n in range(2,9):
                inputs=[f'a{i}' for i in range(n)]
                first=[['z',op,inputs]]
                second=[['y',dual,inputs],['z','NOT',['y']]]
                for variant,expected in [(second,True),([['z',dual,inputs]],False)]:
                    r=run('external.formal_sat',inputs=inputs,first=first,second=variant,outputs=['z'])
                    self.assertTrue(r['agreement']);self.assertEqual(r['independent_equivalent'],expected);rows.append(dict(operator=op,input_count=n,expected=expected,**r))
        save('formal_sat',rows)
    def test_measurements(self):
        a=run('measurements.touchstone',text='# GHZ S RI R 50\n1 0 0 .5 .1 .3 -.1 0 0\n2 0 0 .4 .1 .2 -.1 0 0',ports=2)
        self.assertEqual(a['S_real'][0][1][0],.5);self.assertEqual(a['S_real'][0][0][1],.3)
        b=run('measurements.touchstone',text='# HZ S DB R 50\n1000000000 -6.020599913 90',ports=1);self.assertAlmostEqual(b['S_imag'][0][0][0],.5,places=8)
        self.assertTrue(run('measurements.s_compare',reference=a,actual=a,absolute_tolerance=0)['passed'])
        a=[{'id':'p','unit':'s','value':1,'uncertainty':.01}];b=[{'id':'p','unit':'s','value':1.01,'uncertainty':.01}]
        self.assertTrue(run('measurements.compare_samples',reference=a,actual=b,tolerance=.04)['passed']);self.assertFalse(run('measurements.compare_samples',reference=a,actual=b,tolerance=.02)['passed'])
        f=[{'rule':'min_width','layer':'M1','geometry_id':'a'}];self.assertTrue(run('measurements.dfm_compare',reference=f,actual=f)['passed']);self.assertFalse(run('measurements.dfm_compare',reference=f,actual=[])['passed'])
        x=[{'id':'a','sent_s':0,'received_s':.01,'bits':100}];self.assertTrue(run('measurements.bus_trace',reference=x,actual=x,capacity_bps=10000,window_s=1,tolerance_s=0,load_tolerance=0)['passed'])
        T=np.array([300,350,400,300,350,400,325,375]);J=np.array([1,1,1,2,2,2,3,3])*1e6;L=1e4*J**-2*np.exp(.5/(8.617333262e-5*T))
        r=run('measurements.accelerated_life',stress_K=T.tolist(),current_density=J.tolist(),lifetime_s=L.tolist(),heldout=[False]*6+[True]*2);self.assertGreaterEqual(r['heldout_grade'],95);self.assertAlmostEqual(r['activation_eV'],.5,places=7)
        a=[[1.5e-6,.7],[1.6e-6,.8]];self.assertTrue(run('measurements.photonic_spectrum',reference=a,actual=a,tolerance_dB=0,wavelength_tolerance_m=0)['passed'])
        a=[{'geometry':'g1','temperature_K':300,'vgs_V':1,'vds_V':.2,'ids_A':1e-5}];self.assertTrue(run('measurements.process_device_curves',reference=a,actual=a,current_floor_A=1e-9,relative_tolerance=0)['passed'])
        save('gpu_status',run('measurements.gpu_status'))
    def test_process(self):
        from validate_upgrade084 import layout_fixture
        p=layout_fixture();r=run('process.parameter_audit',**p,tolerance_m=1e-15);self.assertTrue(r['passed']);save('parameter_audit',r)
        m=[{'name':'M1','layer':1,'datatype':0}];self.assertTrue(run('process.layer_datatype',mapping=m,observed=[[1,0]])['passed']);self.assertFalse(run('process.layer_datatype',mapping=m,observed=[[1,2]])['passed'])
        c=[{'id':'TT','process':'typ','temperature_C':27.,'voltage_V':1.0}];self.assertTrue(run('process.corner_mapping',corners=c,requested=c)['passed'])
        text='.model m nmos LEVEL=9\n+ VTH0=0.42';h=hashlib.sha256(text.encode()).hexdigest();self.assertTrue(run('process.model_card_intake',text=text,expected_sha256=h,declared_license='fixture',allowed_licenses=['fixture'])['accepted'])
        with self.assertRaises(Exception):run('process.model_card_intake',text=text,expected_sha256=h,declared_license='not-allowed',allowed_licenses=['fixture'])
    def test_evidence_all_29(self):
        key=Ed25519PrivateKey.generate();pub=base64.b64encode(key.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)).decode();design='a'*64
        rows=[]
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);trust=root/'trust.json';trust.write_text(json.dumps({'test':{'organization':'TEST FIXTURE','public_key':pub,'requirements':list(ROLES),'kinds':['research_fixture']}}))
            for requirement,roles in ROLES.items():
                p=root/requirement;p.mkdir();art=[]
                for role in sorted(roles):
                    path=p/(role+'.txt');path.write_text('TEST ONLY '+role);art.append(dict(role=role,path=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
                m=dict(schema='eda.external-gap.v1',requirement=requirement,authority='test',organization='TEST FIXTURE',kind='research_fixture',design_sha256=design,reviewer='Test fixture',grade=100,artifacts=art,scope='Synthetic fixture only')
                (p/'evidence.json').write_text(json.dumps(m));(p/'signature.txt').write_text(base64.b64encode(key.sign(canonical(m))).decode())
                r=assess_bundle(p,trust,requirement,design);self.assertTrue(r['authenticated']);self.assertFalse(r['eligible_for_human_review']);self.assertFalse(r['certification_issued']);rows.append(dict(requirement=requirement,fixture_authenticated=True,industry_eligible=False))
                with self.assertRaises(Exception):assess_bundle(p,trust,requirement,'b'*64)
                (p/art[0]['path']).write_text('tampered')
                with self.assertRaises(Exception):assess_bundle(p,trust,requirement,design)
                self.assertEqual(run('evidence.intake_status',requirement=requirement)['status'],'awaiting_authorized_evidence')
        self.assertEqual(len(rows),29);save('external_gate_tests',rows)
    def test_scheduler(self):
        from eda.upgrade090.replay import jobs_for
        v={'D01-F01':36,'D01-F02':36};c={'D01-F01':2,'D01-F02':5}
        m={'D01-F01':bytearray(10001),'D01-F02':bytearray(10001)};m['D01-F01'][1]=m['D01-F01'][2]=1;m['D01-F02'][1]=1
        jobs=jobs_for(v,c,m,'root',seconds=0,block=2500);self.assertEqual(len(jobs),4);self.assertTrue(all(x[0]=='D01-F02' for x in jobs));self.assertEqual([(x[5],x[6]) for x in jobs],[(1,2500),(2501,5000),(5001,7500),(7501,10000)])
    def test_missing_args(self):
        for k in OPS:
            if k=='measurements.gpu_status':continue
            with self.subTest(op=k):self.assertRaises(Exception,run,k)
if __name__=='__main__':unittest.main()
