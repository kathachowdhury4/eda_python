import math,unittest,hashlib
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade089.project import OPS
def run(op,**params):return dispatch({'kind':'depth89','parameters':{'operation':op,'parameters':params}})['result']
class Test089(unittest.TestCase):
    def test_timing(self):
        nodes=['a','b','z'];arcs=[{'from':'a','to':'b','delay':2},{'from':'b','to':'z','delay':3},{'from':'a','to':'z','delay':4}]
        p=run('timing.timing_paths',nodes=nodes,arcs=arcs,starts=['a'],ends=['z']);self.assertEqual(p['paths'][0]['delay'],5)
        self.assertTrue(run('timing.hierarchy_abstract',nodes=nodes,arcs=arcs,inputs=['a'],outputs=['z'],abstract=[{'start':'a','end':'z','delay':5}],tolerance=0)['valid'])
        self.assertEqual(run('timing.lvf_table',axes=[[0,1]],mean=[1,3],sigma=[.1,.3],query=[.5])['mean'],2)
        self.assertEqual(run('timing.legalize',cells=[{'id':'a','xy':[0,0]},{'id':'b','xy':[1,0]}],sites=[[0,0],[1,0]])['weighted_displacement'],0)
        p=run('timing.power_grid',shape=[2,2],pitch=1,resistance=1,loads=[[3,1]],sources=[[0,1]]);self.assertAlmostEqual(p['voltage'][1][1],0,places=10);self.assertLess(p['kcl_residual'],1e-10)
        p=run('timing.eco_route',grid=np.zeros((2,3,3),int).tolist(),existing=[{'id':'x','path':[[0,0,0],[0,0,2]]}],changed=['x']);self.assertEqual(len(p[0]['path']),3)
    def test_physical(self):
        self.assertEqual(len(run('physical.pattern_spacing',boxes=[{'pattern':'A','box':[0,1,0,1]},{'pattern':'B','box':[2,3,0,1]}],minimum_by_pair={'A:B':2})),1)
        p=run('physical.capacitance_matrix',nodes=['a','b'],mutual=[['a','b',2]],ground={'a':1,'b':1});self.assertEqual(p['matrix'],[[3,-2],[-2,3]])
        p=run('physical.substrate_network',coords=[[0,0,0],[1,0,0]],edges=[[0,1,2,1]],contacts=[[0,0]],source_currents=[0,1]);self.assertAlmostEqual(p['voltage'][1],2)
        vg=np.array([1,2,2,3,3,4.]);vd=np.array([.2,.3,3,.5,4,1]);u=np.maximum(vg-.7,0);d=np.minimum(vd,u);y=.02*(u*d-d*d/2)*(1+.05*vd)
        p=run('physical.saturation_fit',vgs=vg.tolist(),vds=vd.tolist(),current=y.tolist());self.assertLess(p['relative_rmse'],1e-6)
        p=run('physical.nqs_charge',times=[0,1,2],voltages=[0,1,1],C=2,tau=1);self.assertAlmostEqual(p['charge'][-1],2*(1-math.exp(-2)));self.assertLess(p['conservation_residual'],1e-12)
        self.assertTrue(run('physical.noise_correlation',pairs=[[[1,0],[.2,.1]],[[.2,-.1],[1,0]]])['passive'])
        self.assertTrue(run('physical.provenance',blob='x',expected_sha256=hashlib.sha256(b'x').hexdigest(),license_id='policy',allowed_licenses=['policy'])['accepted'])
        self.assertTrue(run('physical.reference_compare',expected={'a':[2]},actual={'a':[2.01]},tolerances={'a':.01})['passed'])
        p=run('physical.hot_carrier_fit',stress_time=[1,1,2,2],field=[1,2,1,2],degradation=[1,8,4,32]);self.assertAlmostEqual(p['time_exponent'],2);self.assertAlmostEqual(p['field_exponent'],3)
    def test_ams(self):
        p=run('ams.branch_contributions',text='I(a,b) <+ V(a,b)/R;',voltages={'a':4,'b':0},parameters={'R':2});self.assertEqual(p['currents'],{'a':2,'b':-2})
        p=run('ams.event_rc',times=[0,2],levels=[1],R=1,C=1,initial=0,threshold=.5);self.assertAlmostEqual(p['crossings'][0]['time'],math.log(2));self.assertEqual(p['charge_error'],0)
        p=run('ams.charge_switch',capacitances=[1,3],voltages=[4,0],groups=[[0,1]]);self.assertEqual(p['voltage'],[1,1]);self.assertEqual(p['charge_error'],0)
        self.assertEqual(run('ams.sampled_clock',edges=[1,2],jitter=[0,.1],setup=.2,hold=.1,data_edges=[.9])['metastability_windows'],[0])
        p=run('ams.rollback_coupling',A=[[-1,0],[0,-2]],initial=[1,1],duration=1,step=1,tolerance=1e-5);self.assertGreater(p['rejected'],0);self.assertLess(abs(p['state'][0]-math.exp(-1)),.002)
    def test_digital(self):
        p=run('digital.parameters',package={'A':2,'B':'A*3'},overrides={},generate_count=2);self.assertEqual(p['parameters']['B'],6)
        self.assertTrue(run('digital.memory_soundness',depth=4,width=8,operations=[{'kind':'write','address':0,'value':3},{'kind':'forget','address':0},{'kind':'read','address':0}])['sound'])
        net=[['x','AND',['a','b']],['z','BUF',['x']]]
        p=run('digital.at_speed',inputs=['a','b'],netlist=net,outputs=['z'],target='x',direction='rise');self.assertTrue(p['detected'])
        p=run('digital.path_delay',inputs=['a','b'],netlist=net,path=['a','x','z'],delays={'x':1,'z':2});self.assertEqual(p['delay'],3)
        self.assertEqual(run('digital.boundary_scan',cells=['a','b'],connections=[['a','b']],shift=[1,0])['shift_out'],[0,1])
        self.assertIn('vector,1,0',run('digital.tester_vectors',inputs=['a'],outputs=['b'],patterns=[{'a':'1','b':'0'}]))
    def test_system(self):
        p=run('system.bind_ports',components=[{'id':'A','ports':[{'id':'p','direction':'out','interface':'I'}]},{'id':'B','ports':[{'id':'p','direction':'in','interface':'I'}]}],connections=[['A.p','B.p']]);self.assertFalse(p['unbound'])
        r=[{'id':'R','priority':1,'execution':.1,'deadline':.2,'operation':'add','state':'x','value':2}];events=[{'time':0,'runnable':'R'},{'time':.3,'runnable':'R'}]
        self.assertFalse(run('system.rte_schedule',runnables=r,events=events,duration=1)[0]['miss'])
        self.assertEqual(run('system.virtual_ecu',runnables=r,events=events,duration=1,initial={'x':0})['final']['x'],4)
        p=run('system.uds_session',events=[{'time':0,'service':'session_extended'},{'time':3,'service':'extended_read'}],timeout=2);self.assertFalse(p[-1]['accepted'])
        p=run('system.service_discovery',offers=[{'service':1,'instance':2,'major':1,'time':0,'ttl':2,'provider':'p'}],queries=[{'service':1,'instance':2,'major':1,'time':1}]);self.assertEqual(p[0]['providers'],['p'])
        p=run('system.hazard_register',hazards=[{'id':'h','hazard':'h','scenario':'s','assumptions':'a','mitigation':'m','severity':2,'exposure':2,'controllability':3}]);self.assertEqual(p[0]['review_priority'],12)
        self.assertFalse(run('system.independence',components=['a','b','c'],dependencies=[['a','c'],['b','c']],channels=['a','b'])['independent_in_graph'])
        self.assertIn('Not safety-certified',run('system.safety_manual',operations=['x'],limitations=['y'],assumptions=['z']))
        p=run('system.packet_cosim',packets=[{'id':'p','time':0,'bytes':10,'path':['l','m']}],links=[{'id':'l','bps':80,'delay':.1},{'id':'m','bps':80,'delay':.1}]);self.assertAlmostEqual(p[0]['latency'],2.2)
        p=run('system.thermal_relief',mask=np.ones((11,11),int).tolist(),center=[5,5],radius=2,spoke_width=1,clearance=2);self.assertEqual(p[7][7],0);self.assertEqual(p[5][8],1)
    def test_3d(self):
        from eda.reuse_cfd.fv3d.mesh import box_tets
        from eda.upgrade086.fem import Tetra
        import json
        x,t=box_tets((8,8,8),(1,1,1));m=Tetra(x,t);u=x@[1,2,3];fixed=m.bn.tolist()
        p=run('solver3d.budgeted_poisson',nodes=x.tolist(),tets=t.tolist(),conductivity=1,source=0,fixed=fixed,values=u[m.bn].tolist(),memory_bytes=10000000)
        grade=100*(1-np.linalg.norm(np.array(p['solution'])-u)/np.linalg.norm(u));self.assertGreaterEqual(grade,95);self.assertLess(p['residual'],2e-9)
        with self.assertRaises(Exception):run('solver3d.budgeted_poisson',nodes=x.tolist(),tets=t.tolist(),conductivity=1,source=0,fixed=fixed,values=u[m.bn].tolist(),memory_bytes=1)
        a=run('solver3d.absorbing_guide',frequency_hz=1e9,cutoff_hz=0,length=.3,pml_length=.4,points=500,strength=4)
        b=run('solver3d.absorbing_guide',frequency_hz=1e9,cutoff_hz=0,length=.3,pml_length=.4,points=1000,strength=4)
        self.assertLess(b['reflection'],.05);self.assertLess(b['residual'],1e-8)
        d=np.linspace(0,.2,2001);c=run('solver3d.cohesive_law',opening=d.tolist(),stiffness=100,peak_traction=2,fracture_energy=.2)
        energy=float(np.trapezoid(c['traction'],d));self.assertAlmostEqual(energy,.2,places=6)
        z=run('qualification.boundary_audit',nodes=x.tolist(),tets=t.tolist(),boundary=[{'kind':'dirichlet','nodes':fixed}],initial=u.tolist());self.assertTrue(z['complete'])
        from pathlib import Path
        q=Path('reports/upgrade089/3d_benchmarks.json');q.parent.mkdir(exist_ok=True,parents=True);q.write_text(json.dumps(dict(poisson_grade=grade,poisson_residual=p['residual'],poisson_cells=p['cells'],poisson_dofs=len(x),pml_coarse=a,pml_fine=b,cohesive_energy=energy,cohesive_reference=.2,scope='analytic CPU/1D modal/cohesive constitutive tests, no CUDA or arbitrary geometry qualification'),indent=2))
    def test_qualification(self):
        self.assertTrue(run('qualification.dimensions',equation='V*I',variables={'V':[1,2,-3,-1,0,0,0],'I':[0,0,0,1,0,0,0]},target=[1,2,-3,0,0,0,0])['matches'])
        p=run('qualification.corner_audit',required=['a','b'],observations=[{'id':'a','actual':1,'reference':1,'uncertainty':.01}],limit=.1);self.assertEqual(p['missing'],['b'])
        a={'id':'a','layer':1,'polygon':[[0,0],[1,0],[1,1],[0,1],[0,0]]};b={'id':'b','layer':1,'polygon':[[1,0],[2,0],[2,1],[1,1],[1,0]]}
        self.assertEqual(run('qualification.photonic_connectivity',shapes=[a,b],layer=1),[['a','b']])
        p=run('qualification.odb_features',text='L 0 0 1 1 2 P 0');self.assertEqual(p,run('qualification.odb_features',text=p['canonical']))
    def test_all(self):
        self.assertEqual(len(OPS),44)
        for p in OPS:
            with self.subTest(p=p):
                with self.assertRaises(Exception):run(p)
if __name__=='__main__':unittest.main()
