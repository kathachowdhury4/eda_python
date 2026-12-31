import unittest,math,base64,tempfile
from pathlib import Path
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade088.project import OPS
from eda.upgrade088 import rf
def run(op,**kw):return dispatch({'kind':'depth88','parameters':{'operation':op,'parameters':kw}})['result']
class Test088(unittest.TestCase):
    def test_convex_conforming_mesh(self):
        import cadquery as cq
        from eda.upgrade086.fem import Tetra
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'cube.step';cq.exporters.export(cq.Workplane('XY').box(4,4,4),str(p));data=base64.b64encode(p.read_bytes()).decode()
            r=run('cadmesh.convex_tets',data=data,fmt='step')
            self.assertAlmostEqual(r['mesh_volume_m3'],64e-9,places=15);self.assertAlmostEqual(r['volume_grade'],100,places=8)
            m=Tetra(r['nodes'],r['tets']);self.assertEqual(len(m.boundary),len(r['boundary']))
            p=Path(tmp)/'sphere.step';cq.exporters.export(cq.Workplane('XY').sphere(3),str(p));r=run('cadmesh.convex_tets',data=base64.b64encode(p.read_bytes()).decode(),fmt='step',tolerance=.03,angular=.12)
            self.assertGreater(r['volume_grade'],95)
            import json;d=Path('reports/upgrade088');d.mkdir(exist_ok=True,parents=True);(d/'cadmesh.json').write_text(json.dumps({k:v for k,v in r.items() if k not in ('nodes','tets','boundary')},indent=2))
    def test_multimode(self):
        r=run('rf.multimode',size_m=[.04,.025,.018],subdivisions=[6,5,5],frequency_hz=8e9,modes=[['TE',1,0],['TE',0,1],['TE',2,0]],order=2)
        self.assertLess(r['linear_residual'],1e-7);self.assertLess(r['reciprocity'],1e-7);self.assertLess(r['unitarity_error'],1e-7);self.assertGreaterEqual(r['grade'],95)
        d=Path('reports/upgrade088');d.mkdir(exist_ok=True,parents=True);import json;(d/'multimode.json').write_text(json.dumps(r,indent=2))
    def test_radiated_power(self):
        from scipy.constants import mu_0,c
        f=1e9;k=2*math.pi*f/c;ref=mu_0*c*k*k/(12*math.pi)
        r=run('rf.radiated_power',points=[[0,0,0]],current_real=[[0,0,1]],current_imag=[[0,0,0]],frequency_hz=f,orders=[12,24,48])
        self.assertAlmostEqual(r['history'][-1]['power_W']/ref,1,delta=1e-8)
    def test_device_calibration(self):
        r=run('physics.high_field_mobility',field=[0,1e4,1e9],mobility_low=.1,saturation_velocity=1e5);self.assertAlmostEqual(r[0],.1);self.assertAlmostEqual(r[-1]*1e9,1e5,delta=.1)
        self.assertTrue(np.allclose(run('physics.density_gradient',density=np.ones((4,4,4)).tolist(),spacing=[1e-9]*3,relative_mass=.2),0))
        E=np.linspace(1e5,5e5,10);r=run('physics.ionization_fit',field=E.tolist(),coefficient=(1e6*np.exp(-2e5/E)).tolist());self.assertAlmostEqual(r['B_V_m'],2e5,places=5)
        r=run('physics.electrothermal_device',voltage=[0,1,2],ambient=300,Rth=10,conductance=.1,tempco=.01);self.assertAlmostEqual(r['temperature'][2],300+4/(1-.04))
        V=np.array([1,2,1,2,3.]);T=np.array([300,300,400,400,350.]);I=1e-6*np.exp(.5*V-.2/8.617333262145e-5/T)
        r=run('physics.leakage_fit',voltage=V.tolist(),temperature=T.tolist(),current=I.tolist());self.assertAlmostEqual(r['activation_eV'],.2,places=8);self.assertLess(r['relative_error'],1e-10)
        j=np.array([1,2,1,2,3.])*1e6;life=1e4*j**-2*np.exp(.5/8.617333262145e-5/T);r=run('physics.em_fit',current_density=j.tolist(),temperature=T.tolist(),lifetime=life.tolist());self.assertAlmostEqual(r['current_exponent'],2,places=7)
        r=run('physics.trap_recovery',times=[0,1,10],stress_duration=10,amplitude=1,exponent=.5,recovery_tau=2);self.assertGreater(r[0],r[-1])
    def test_reliability(self):
        r=run('physics.viscoplastic_cycle',strain=[0,.01,-.01,0],dt=.1,E=1000,yield_stress=2,viscosity=10);self.assertGreater(r['dissipation'],0)
        r=run('physics.vibration_damage',frequencies=[1,2,3],stress_psd=[1,1,1],duration=10,basquin_C=1e9,exponent=2);self.assertAlmostEqual(r['variance'],2)
    def test_optical_bend(self):
        r=run('physics.optical_bend',shape=[24,24],spacing_m=[.5e-6]*2,wavelength_m=1.55e-6,steps=8,dz_m=.5e-6,index_clad=1.44,index_core=1.46,core_radius_m=2e-6,bend_radius_m=100e-6)
        self.assertAlmostEqual(r['output_power'],1,places=10)
    def test_timing(self):
        r=run('timing.cdc_reconvergence',nodes=['a','b','c','d'],edges=[['a','c'],['b','c'],['c','d']],domains={'a':'x','b':'y','d':'x'},synchronizers=[]);self.assertEqual(r['reconvergence'][0]['node'],'c');self.assertEqual(r['crossings'][0]['node'],'d')
        r=run('timing.exceptions',paths=[{'from':'a','to':'z','launch_clock':'x','capture_clock':'y'}],async_groups=[['x'],['y']],false_paths=[],multicycle=[{'from':'a','to':'z','setup':3}]);self.assertTrue(r[0]['excluded']);self.assertEqual(r[0]['hold_cycles'],2)
        self.assertEqual(run('timing.latch_borrow',arrival=3,open_time=1,close_time=5,setup=.5,next_deadline=8)['borrow'],2)
        self.assertEqual(run('timing.delay_tail',samples=list(range(10)),quantile=.9)['quantile'],9)
        self.assertAlmostEqual(run('timing.spatial_delay',voltage=[.9],temperature=[310],nominal=[1],reference_voltage=1,reference_temperature=300,voltage_coefficient=1,temperature_coefficient=.01)[0],1.2)
        self.assertEqual(run('timing.matched_timing',reference={'a':1},actual={'a':2},tolerance=.1)['violations'],['a'])
        self.assertEqual(run('timing.balanced_clock_tree',points=[[-1,0],[1,0]],source=[0,0])['skew_length'],0)
    def test_interop(self):
        r=run('interop.lef_macros',text='MACRO X SIZE 10 BY 20 ; OBS LAYER M1 ; RECT 1 2 3 4 ; END END X')
        self.assertEqual(run('interop.lef_macros',text=r['canonical_lef'])['macros'],r['macros'])
        self.assertEqual(run('interop.def_fixed',text='- X A + FIXED ( 1 -2 ) FN ;')['X']['xy'],[1,-2])
        mods={'top':{'ports':['a','z'],'instances':[{'name':'i','type':'leaf','connections':{'p':'a','q':'z'}}]},'leaf':{'ports':['p','q'],'instances':[{'name':'g','type':'BUF','connections':{'I':'p','O':'q'}}]}}
        r=run('interop.hierarchy',modules=mods,top='top');self.assertEqual(r[0]['connections'],{'I':'a','O':'z'});self.assertTrue(run('interop.compare_netlists',first=r,second=r)['equal'])
        self.assertEqual(run('interop.gf2_decompress',matrix=[[1,1],[1,0]],seed=[1,1]),[0,1])
        xml='<AUTOSAR xmlns="http://autosar.org/schema/r4.0"><AR-PACKAGES><SHORT-NAME>A</SHORT-NAME></AR-PACKAGES></AUTOSAR>';r=run('interop.arxml',xml=xml);self.assertEqual(run('interop.arxml',xml=r['xml'])['short_names'],['A'])
        self.assertEqual(len(run('interop.bom',items=[{'manufacturer':'A','mpn':'B','revision':'1','reference':'R1','lifecycle':'active'}])),1)
        self.assertFalse(run('interop.layer_map',layers=[[1,0],[2,0]],allowed=[[1,0]])['valid'])
    def test_board(self):
        self.assertAlmostEqual(run('board.stackup',layers=[{'name':'M1','kind':'copper','thickness_m':1e-5},{'name':'D','kind':'dielectric','thickness_m':1e-4,'epsilon_r':4}])['total_thickness_m'],.00011)
        self.assertGreater(run('board.coax_via',radius=1e-4,antipad_radius=3e-4,epsilon_r=4,height=.001,frequency_hz=1e9)['impedance_ohm'],0)
        self.assertTrue(run('board.differential_pair',path_a=[[0,0],[1,0]],path_b=[[0,1],[1,1]],spacing_min=.9,spacing_max=1.1,skew_limit=.01)['skew_pass'])
        self.assertAlmostEqual(run('board.bend_strain',thickness=.001,radius=.01)['outer_strain'],.05)
        self.assertEqual(run('board.drill_alignment',pad_centers=[[0,0]],drill_centers=[[.5,0]],pad_radius=1,drill_radius=.2,min_ring=.4)['violations'],[0])
        r=run('board.density_fill',mask=[[0]*4 for _ in range(4)],window=2,min_fraction=.25,max_fraction=.75,keepout=[[0]*4 for _ in range(4)]);self.assertFalse(r['high_windows'])
    def test_systems(self):
        self.assertGreater(run('systems.canfd_duration',payload_bytes=64,nominal_bps=500000,data_bps=2000000,nominal_bits=30,data_overhead_bits=25)['duration_s'],0)
        self.assertEqual(run('systems.lin_schedule',slots=[['a',1],['b',2]],cycles=2,jitter=[0,.1])[-1]['scheduled'],4)
        self.assertEqual(run('systems.transport_segments',payload=list(range(30)))['reassembled'],list(range(30)))
        self.assertAlmostEqual(run('systems.static_bus_schedule',cycle=10,slots=[['a',0,2],['b',4,3]])['utilization'],.5)
        self.assertEqual(run('systems.packet_fault_replay',packets=[{'id':'a','time':0},{'id':'b','time':1}],faults=[{'id':'a','kind':'drop'}])['dropped'],['a'])
        self.assertEqual(run('systems.safety_trace',requirements=[{'id':'R'}],tests=[{'id':'T','passed':False}],links=[['R','T']])['failed'],['R'])
        self.assertEqual(run('systems.fmea',items=[{'id':'F','effect':'e','failure_mode':'f','component':'c','severity':2,'occurrence':3,'detection':4}])[0]['rpn'],24)
        self.assertFalse(run('systems.memory_isolation',regions=[{'name':'a','start':0,'size':10,'partition':'A'},{'name':'b','start':8,'size':10,'partition':'B'}])['pass_check'])
    def test_all_operations(self):
        self.assertEqual(len(OPS),42)
        for op in OPS:
            with self.subTest(op=op):
                with self.assertRaises(Exception):run(op)
if __name__=='__main__':unittest.main()
