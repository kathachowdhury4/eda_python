"""Manufactured or exact-reference checks for U087 3D/EDA depth."""
import unittest,math,base64,tempfile
from pathlib import Path
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade086 import fem
from eda.upgrade087.project import OPS
def run(op,**kwargs):return dispatch({'kind':'depth87','parameters':{'operation':op,'parameters':kwargs}})['result']
def step(s):
    import cadquery as cq
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'x.step';cq.exporters.export(s,str(p));return base64.b64encode(p.read_bytes()).decode()
class TestUpgrade087(unittest.TestCase):
    def test_cad_curved_brep(self):
        import cadquery as cq
        s=cq.Workplane('XY').circle(2).extrude(3)
        data=step(s);r=run('cad.describe',data=data,fmt='step')
        self.assertAlmostEqual(r['volume_mm3'],12*math.pi,places=6);self.assertGreater(len(r['surface']['triangles']),20)
        self.assertFalse(r['surface']['nonmanifold_edges']);self.assertFalse(r['surface']['open_edges'])
    def test_cad_boolean_and_mesh(self):
        import cadquery as cq
        a=step(cq.Workplane('XY').box(4,4,4));b=step(cq.Workplane('XY').box(2,2,6))
        r=run('cad.boolean',first={'data':a,'format':'step'},second={'data':b,'format':'step'},operation='difference')
        self.assertAlmostEqual(r['volume_mm3'],48,places=7)
        m=run('cad.voxel_mesh',data=a,fmt='step',counts=[4,4,4])
        self.assertLess(m['metrics']['brep_relative_volume_error'],1e-8)
    def test_iges_and_nonconvex_intersection(self):
        import cadquery as cq
        from OCP.IGESControl import IGESControl_Writer
        shape=cq.Workplane('XY').circle(2).extrude(3).val()
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'cylinder.iges';w=IGESControl_Writer('MM',1)
            self.assertTrue(w.AddShape(shape.wrapped));self.assertTrue(w.Write(str(p)))
            data=base64.b64encode(p.read_bytes()).decode()
        r=run('cad.describe',data=data,fmt='iges')
        self.assertAlmostEqual(r['volume_mm3'],12*math.pi,places=5);self.assertFalse(r['surface']['nonmanifold_edges'])
        # Intersect a non-convex box-with-through-hole with a half-box.
        a=cq.Workplane('XY').box(4,4,4).cut(cq.Workplane('XY').box(2,2,6))
        b=cq.Workplane('XY').box(2,4,4).translate((1,0,0))
        r=run('cad.boolean',first={'data':step(a),'format':'step'},second={'data':step(b),'format':'step'},operation='intersection')
        self.assertAlmostEqual(r['volume_mm3'],24,places=7)
    def test_graded_tets(self):
        r=run('geometry.graded_tets',axes=[[0,.1,.5,1],[0,.25,1],[0,.2,1]])
        self.assertAlmostEqual(r['volume'],1);self.assertGreater(r['maximum_cell_volume'],r['minimum_cell_volume'])
    def test_curved_jacobian(self):
        import itertools
        v=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]],float);p=np.vstack([v,[(v[i]+v[j])/2 for i,j in itertools.combinations(range(4),2)]])
        r=run('geometry.quadratic_jacobians',nodes=p.tolist(),tets10=[list(range(10))]);self.assertAlmostEqual(r['minimum'][0],1);self.assertFalse(r['inverted_elements'])
        p[4]=[-2,0,0];r=run('geometry.quadratic_jacobians',nodes=p.tolist(),tets10=[list(range(10))]);self.assertEqual(r['inverted_elements'],[0])
    def test_monolithic_energy(self):
        x,t=fem.box([4,4,4],[1,1,1]);m=fem.Tetra(x,t);l=np.flatnonzero(x[:,0]==0);h=np.flatnonzero(x[:,0]==1)
        r=run('coupled.solve',nodes=x.tolist(),tets=t.tolist(),sigma=3,alpha=.05,thermal_k=10,ambient=300,electric_fixed=np.r_[l,h].tolist(),electric_values=np.r_[np.zeros(len(l)),np.full(len(h),2)].tolist(),thermal_fixed=m.bn.tolist(),thermal_values=[300]*len(m.bn))
        self.assertGreater(max(r['temperature']),300);self.assertGreater(r['joule_W'],12);self.assertAlmostEqual(r['joule_W'],r['electric_W'],places=7);self.assertAlmostEqual(r['joule_W'],r['thermal_out_W'],places=7);self.assertLess(r['residual_history'][-1],1e-9)
        ref=fem.electrothermal([4,4,4],[1,1,1],2,3,.05,10,300,1e8,.25,1e-5)
        self.assertLess(np.max(abs(np.asarray(r['temperature'])-ref['temperature'])),1e-6)
    def test_debye_relaxation(self):
        d=.02;steps=100;eps=2;de=3;tau=.5
        r=run('dispersive.solve',shape=[4,4,4],spacing=[.2]*3,dt=d,steps=steps,epsilon_inf=eps,delta_epsilon=de,tau=tau,initial='relaxation')
        # D=1 constant; trapezoidal integration of scalar linear Debye ODE.
        steady=de/(eps+de);k=(1+de/eps)/tau;ratio=(1-k*d/2)/(1+k*d/2);expected=steady+(1-steady)*ratio**steps
        self.assertAlmostEqual(r['trace'][-1][2],expected,places=10);self.assertAlmostEqual(eps*r['trace'][-1][1]+r['trace'][-1][2],1,places=10)
        self.assertLessEqual(r['trace'][-1][3],r['trace'][0][3])
    def test_debye_wave(self):
        r=run('dispersive.solve',shape=[12,6,4],spacing=[.1]*3,dt=.02,steps=30,epsilon_inf=2,delta_epsilon=1,tau=.1);self.assertLess(r['displacement_divergence'],1e-8)
    def test_rf_network(self):
        r=run('electronics.impedance',frequency_hz=[1e6,4e6],conductivity=5e7);self.assertAlmostEqual(r['skin_depth_m'][0]/r['skin_depth_m'][1],2)
        p=run('electronics.passivity_projection',matrices=[[[[2,0],[0,0]],[[0,0],[.5,0]]]]);self.assertAlmostEqual(p['after'][0],1)
        r=run('electronics.rectangular_modes',width=1,height=.5,modes=[[1,0],[2,0],[0,1]],frequency=2e8);self.assertAlmostEqual(r['cutoff_Hz'][0],299792458/2);self.assertTrue(np.allclose(r['orthogonality'],np.eye(3),atol=1e-12))
        f=[[[0,0],[.5,0]],[[.5,0],[0,0]]];c=run('electronics.optical_cascade',blocks=[f,f]);self.assertAlmostEqual(c[1][0][0],.25)
    def test_optical_nonlinear(self):
        r=run('electronics.kerr_split_step',field=[[1,0]]*16,dt=.1,dz=.01,steps=10,beta2=0,gamma=2)
        self.assertAlmostEqual(r['field'][0][0],math.cos(.2),places=10);self.assertAlmostEqual(r['field'][0][1],math.sin(.2),places=10);self.assertLess(r['relative_energy_error'],1e-10)
        self.assertAlmostEqual(run('electronics.thermal_shift',wavelength=1.5,group_index=3,dn_dT=.001,delta_T=2,expansion=0,effective_index=2),.001)
    def test_device_measured_kernels(self):
        self.assertAlmostEqual(run('electronics.fermi_half',eta=[0])[0],.765147024625408,places=8)
        z=np.linspace(-10,10,10001);r=run('electronics.implant_profile',depth=z.tolist(),dose=2,range_m=0,straggle=1,diffusivity=.1,time_s=1);self.assertAlmostEqual(float(np.trapezoid(r,z)),2,places=8)
        r=run('electronics.covariance',samples=[[1,2],[2,4],[3,6]]);self.assertTrue(np.allclose(r['covariance'],[[1,2],[2,4]]))
        r=run('electronics.flicker_fit',frequency=[1,10,100,1000],noise=[2,.2,.02,.002]);self.assertAlmostEqual(r['exponent'],1);self.assertAlmostEqual(r['coefficient'],2)
        self.assertAlmostEqual(run('electronics.noise_integral',frequency=[0,10],psd=[2,2]),math.sqrt(20))
    def test_digital_timing(self):
        self.assertEqual(run('digital.generated_clock',period=10,divide=2,multiply=1,phase=1,latency=2)['period'],20)
        self.assertEqual(run('digital.crosstalk_windows',victim=[0,2],aggressors=[[1,3,.1],[3,4,.2]])['worst_aligned_delay'],.1)
        self.assertEqual(run('digital.recovery_removal',clock_edges=[0,10,20],release_edges=[9,15],recovery=2,removal=1)['violations'],[0])
        self.assertEqual(run('digital.gate_enable',clock_rising=[1],clock_falling=[3],transitions=[.5,2,4],setup=.1,hold=.1)['unsafe_transitions'],[2])
        r=run('digital.sva_eventually',trigger=[1,0,1,0,0],response=[0,1,0,0,0],min_delay=1,max_delay=2);self.assertEqual(r['failures'],[2])
        message='11010011101100';remainder=int(message,2)<<4
        while remainder.bit_length()>4:remainder^=0b10011<<(remainder.bit_length()-5)
        self.assertEqual(run('digital.lbist',bits=list(map(int,message)),width=4,polynomial=3,seed=0),remainder)
        r=run('digital.scan_partition',cells=[['a','x'],['b','x'],['c','y']],chains_per_domain={'x':2,'y':1});self.assertEqual(r['y'],[['c']])
    def test_vehicle_safety_reliability(self):
        self.assertEqual(run('digital.nvm_regions',capacity=10,regions=[['a',0,4],['b',5,5]])['remaining'],1)
        r=run('digital.someip',service=1,method=2,client=3,session=4,payload=[9,8]);self.assertEqual(r,[0,1,0,2,0,0,0,10,0,3,0,4,1,1,0,0,9,8])
        self.assertAlmostEqual(run('digital.fault_tree_probability',probabilities={'a':.1,'b':.2,'c':.3},cutsets=[['a','b'],['a','c']])['probability'],.044)
        r=run('digital.weibull_fit',times=[1.,2.,3.,4.,5.],failures=[True,True,True,False,False]);self.assertGreater(r['shape'],0);self.assertGreater(r['scale'],0)
    def test_replay_checkpoint_roundtrip(self):
        from eda.upgrade087.replay import store,aggregate
        from eda.upgrade087.checkpoint import combine,restore
        import tempfile
        row=lambda i:dict(slot=i,id=f"TEST-{i}",input_hash="unit-fixture",version=36,grade=100.,status="passed",output_sha256="unit-fixture",digest_match=True)
        with tempfile.TemporaryDirectory() as tmp:
            t=Path(tmp)
            for n in ['a','b']:(t/n/'D01-F01').mkdir(parents=True)
            store(t/'a/D01-F01',[row(1),row(2)]);store(t/'b/D01-F01',[row(2),row(3)])
            r=combine([t/'a',t/'b'],t/'replay.jsonl.gz');self.assertEqual(r['attempted'],3);self.assertEqual(r['duplicate_executions_excluded'],1)
            restore(t/'replay.jsonl.gz',t/'restored');self.assertEqual(aggregate(t/'restored')['passed'],3)
    def test_operation_contracts(self):
        for op in OPS:
            with self.subTest(op=op):
                with self.assertRaises(Exception):run(op)
if __name__=='__main__':unittest.main()
